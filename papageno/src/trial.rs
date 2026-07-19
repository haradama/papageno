//! The stats-only trial evaluator -- the core of this tool's whole design.
//!
//! Runs the *real* dada2 pipeline stages (via the `papageno-core` crate) for
//! one candidate `(trunc_len_f, trunc_len_r)` pair, but immediately reduces
//! every sample down to a small [`SampleTrackStats`] and discards the ASV
//! sequences -- nothing beyond per-sample integers is ever kept, written to
//! disk, or returned. This is what makes a trial cheap enough to run dozens
//! of times in a search loop: it pays for real
//! denoising/merging/chimera-detection compute, but never for sequence-table
//! assembly, FASTA formatting, or any I/O.
//!
//! Mirrors dada2's own tutorial "track reads through the pipeline" table
//! (`getN <- function(x) sum(getUniques(x))` applied after each stage), and
//! calls `papageno-core`'s existing public APIs unmodified.

use crate::subsample::SampleReads;
use papageno_core::align::build_score;
use papageno_core::chimera::is_bimera_denovo_table;
use papageno_core::dada::{clustering_summary, DadaOpts};
use papageno_core::io::{derep_fastq, filter_pairs, Derep, FilterParams};
use papageno_core::merge::{merge_pairs, MergeParams};
use papageno_core::multi_sample::{collapse_no_mismatch, make_sequence_table, OrderBy};
use papageno_core::pipeline::{dada as run_dada, learn_errors};
use papageno_core::sequence::nt2int;
use rayon::prelude::*;

/// One sample's read counts as they survive each pipeline stage --
/// the only thing a `trunc_len` search needs, never the sequences.
#[derive(Clone, Debug, serde::Serialize)]
pub struct SampleTrackStats {
    pub name: String,
    pub input: u32,
    pub filtered: u32,
    pub denoised_f: u32,
    pub denoised_r: u32,
    pub merged: u32,
    pub non_chimeric: u32,
}

/// One candidate parameter set to evaluate. `trim_left`/`max_ee` are fixed
/// (known primer lengths / a user-chosen quality ceiling), matching the
/// reference tool's own scope -- only `trunc_f`/`trunc_r` are searched over
/// (see `search.rs`).
#[derive(Clone, Copy, Debug)]
pub struct TrialParams {
    pub trunc_f: usize,
    pub trunc_r: usize,
    pub trim_left_f: usize,
    pub trim_left_r: usize,
    pub max_ee_f: f64,
    pub max_ee_r: f64,
    pub min_overlap: u32,
    /// Lower than dada2's production default (10) is fine for search; the
    /// chosen `trunc_len` is meant to be re-run at full `--max-consist` on
    /// the full dataset for production output.
    pub max_consist: usize,
    /// `false` skips `removeBimeraDenovo` entirely for extra speed; the
    /// `non_chimeric` field then just mirrors `merged`. Chimera detection
    /// itself needs no *output* sequences either way -- see the chimera
    /// branch below, which only ever reads back per-column counts.
    pub compute_chimera: bool,
}

/// Evaluate one candidate `(trunc_f, trunc_r)` pair against every sample,
/// returning each sample's track-stats row. Samples that end up with zero
/// filtered reads for this candidate are reported with zeros for every
/// downstream stage rather than aborting the whole trial -- an intentionally
/// more forgiving failure mode than a production denoising run would use,
/// appropriate for a search loop that must be able to score (and reject) bad
/// candidates rather than crash on them.
pub fn evaluate_trial(
    samples: &[SampleReads],
    params: &TrialParams,
    opts: &DadaOpts,
) -> Vec<SampleTrackStats> {
    let filt_params = FilterParams {
        trunc_len: [params.trunc_f, params.trunc_r],
        trim_left: [params.trim_left_f, params.trim_left_r],
        max_ee: [params.max_ee_f, params.max_ee_r],
        ..FilterParams::default()
    };

    struct Filtered {
        input: u32,
        filtered: u32,
        derep_f: Option<Derep>,
        derep_r: Option<Derep>,
    }

    // --- filterAndTrim + derepFastq, per sample (independent -> parallel) ---
    let filtered: Vec<Filtered> = samples
        .par_iter()
        .map(|s| {
            let input = s.fwd.len() as u32;
            let (ff, fr) = filter_pairs(&s.fwd, &s.rev, &filt_params);
            if ff.is_empty() {
                Filtered {
                    input,
                    filtered: 0,
                    derep_f: None,
                    derep_r: None,
                }
            } else {
                let filtered = ff.len() as u32;
                Filtered {
                    input,
                    filtered,
                    derep_f: Some(derep_fastq(&ff)),
                    derep_r: Some(derep_fastq(&fr)),
                }
            }
        })
        .collect();

    let mut stats: Vec<SampleTrackStats> = samples
        .iter()
        .zip(filtered.iter())
        .map(|(s, f)| SampleTrackStats {
            name: s.name.clone(),
            input: f.input,
            filtered: f.filtered,
            denoised_f: 0,
            denoised_r: 0,
            merged: 0,
            non_chimeric: 0,
        })
        .collect();

    // Only samples with surviving reads feed the shared multi-sample
    // `learn_errors` pool -- keeps a degenerate candidate for one sample
    // (e.g. trunc_len too aggressive) from affecting the others, and avoids
    // ever handing a zero-unique derep into the pooled error-learning step.
    let live_idx: Vec<usize> = filtered
        .iter()
        .enumerate()
        .filter(|(_, f)| f.derep_f.is_some())
        .map(|(i, _)| i)
        .collect();
    if live_idx.is_empty() {
        return stats;
    }

    let dereps_f: Vec<Derep> = live_idx
        .iter()
        .map(|&i| filtered[i].derep_f.clone().unwrap())
        .collect();
    let dereps_r: Vec<Derep> = live_idx
        .iter()
        .map(|&i| filtered[i].derep_r.clone().unwrap())
        .collect();

    // --- learnErrors, forward/reverse pooled separately (dada2's own
    // standard two-model workflow). `learn_errors` is already multithreaded
    // and size-aware scheduled inside `papageno_core::pipeline`.
    let err_f = learn_errors(&dereps_f, opts, params.max_consist);
    let err_r = learn_errors(&dereps_r, opts, params.max_consist);

    let merge_params = MergeParams {
        min_overlap: params.min_overlap,
        ..MergeParams::default()
    };

    struct PerSample {
        denoised_f: u32,
        denoised_r: u32,
        merged_seqs: Vec<(Vec<u8>, u32)>,
    }

    // --- dada() + mergePairs, per sample (independent given the pooled,
    // already-fixed error matrices -> parallel) ---
    let per_sample: Vec<PerSample> = (0..live_idx.len())
        .into_par_iter()
        .map(|k| {
            let df = &dereps_f[k];
            let dr = &dereps_r[k];
            let (bf, outcomes_f) = run_dada(df, &err_f.err_out, opts, &[]);
            let (br, outcomes_r) = run_dada(dr, &err_r.err_out, opts, &[]);
            let clustering_f = clustering_summary(&bf);
            let clustering_r = clustering_summary(&br);
            // dada2's clustering never drops a read -- every derep unique
            // ends up assigned to some cluster -- so this sum equals
            // `filtered` in the common (no-priors) configuration this port
            // implements; kept as an explicit sum (rather than just
            // reusing `filtered`) so it stays correct if that ever changes.
            let denoised_f: u32 = clustering_f.iter().map(|c| c.abundance).sum();
            let denoised_r: u32 = clustering_r.iter().map(|c| c.abundance).sum();
            let merged = merge_pairs(
                &df.map,
                &outcomes_f,
                &clustering_f,
                &dr.map,
                &outcomes_r,
                &clustering_r,
                &merge_params,
            );
            let merged_seqs = merged
                .into_iter()
                .map(|m| (m.sequence, m.abundance))
                .collect();
            PerSample {
                denoised_f,
                denoised_r,
                merged_seqs,
            }
        })
        .collect();

    for (k, &i) in live_idx.iter().enumerate() {
        stats[i].denoised_f = per_sample[k].denoised_f;
        stats[i].denoised_r = per_sample[k].denoised_r;
        stats[i].merged = per_sample[k].merged_seqs.iter().map(|(_, a)| *a).sum();
    }

    // --- removeBimeraDenovo (method="consensus", dada2's own default) ---
    // Builds a real sequence table (needed: chimera calling is inherently
    // sequence-based) but only ever reads back per-column counts -- the
    // table itself is dropped at the end of this function, never returned.
    if params.compute_chimera {
        // `per_sample` is already indexed 0..live_idx.len() in the same
        // order as `live_idx`, so `make_sequence_table`'s own `counts[k]`
        // lines up directly with `live_idx[k]` below -- no re-lookup needed.
        let samples_for_table: Vec<Vec<(Vec<u8>, u32)>> =
            per_sample.iter().map(|p| p.merged_seqs.clone()).collect();
        let seqtab = make_sequence_table(&samples_for_table, OrderBy::Abundance);
        let seqtab = collapse_no_mismatch(&seqtab, 20, OrderBy::Abundance, false);
        // Same consensus-method defaults the full pipeline uses, not
        // arbitrary test values.
        let score = build_score(opts.align.match_, opts.align.mismatch);
        let encoded: Vec<Vec<u8>> = seqtab.sequences.iter().map(|s| nt2int(s)).collect();
        let seq_refs: Vec<&[u8]> = encoded.iter().map(|s| s.as_slice()).collect();
        let is_bimeric = is_bimera_denovo_table(
            &seqtab.counts,
            &seq_refs,
            0.9,
            1.0,
            1.5,
            2,
            false,
            4,
            &score,
            opts.align.gap_p,
            16,
        );
        for (k, &i) in live_idx.iter().enumerate() {
            let non_chimeric: u32 = seqtab.counts[k]
                .iter()
                .zip(is_bimeric.iter())
                .filter(|(_, bimeric)| !**bimeric)
                .map(|(c, _)| *c)
                .sum();
            stats[i].non_chimeric = non_chimeric;
        }
    } else {
        for &i in &live_idx {
            stats[i].non_chimeric = stats[i].merged;
        }
    }

    stats
}
