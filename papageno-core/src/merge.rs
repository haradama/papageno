//! Alignment evaluation primitives `mergePairs` builds on, matching
//! `evaluate.cpp`'s `C_eval_pair`/`C_pair_consensus`. Operate on ACGT+`-`
//! alignment strings (the decoded form `align.rs`'s `nwalign_*` functions
//! produce after `sequence::int2nt`), not internal-encoded bytes.

/// Match/mismatch/indel counts within an alignment's *internal* region —
/// terminal gaps (where either side hasn't started yet) are excluded
/// (`C_eval_pair`, `evaluate.cpp:73`).
///
/// If the entire alignment turns out to be terminal gapping on one side or
/// the other (can genuinely happen: with `mergePairs`' heavily-penalizing
/// alignment parameters, a single internal mismatch can cost more than
/// shifting the reads past each other entirely, making an ends-free
/// zero-overlap "alignment" the higher-scoring choice — a case verified
/// against real R), `start` ends up greater than `end` and all three counts
/// are correctly `0` (the internal region is empty).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PairEval {
    pub matches: u32,
    pub mismatches: u32,
    pub indels: u32,
}

pub fn eval_pair(s1: &[u8], s2: &[u8]) -> PairEval {
    assert_eq!(
        s1.len(),
        s2.len(),
        "Aligned strings are not the same length."
    );
    let n = s1.len() as i64;

    // Find start of alignment (end of initial terminal gapping).
    let (mut s1gap, mut s2gap) = (true, true);
    let mut start: i64 = -1;
    loop {
        start += 1;
        s1gap = s1gap && (start < n && s1[start as usize] == b'-');
        s2gap = s2gap && (start < n && s2[start as usize] == b'-');
        if !((s1gap || s2gap) && start < n) {
            break;
        }
    }

    // Find end of alignment (start of terminal gapping), scanning backward.
    let (mut s1gap, mut s2gap) = (true, true);
    let mut end: i64 = n;
    loop {
        end -= 1;
        s1gap = s1gap && (end >= 0 && s1[end as usize] == b'-');
        s2gap = s2gap && (end >= 0 && s2[end as usize] == b'-');
        if !((s1gap || s2gap) && end >= start) {
            break;
        }
    }

    let mut eval = PairEval {
        matches: 0,
        mismatches: 0,
        indels: 0,
    };
    let mut i = start;
    while i <= end {
        let idx = i as usize;
        if s1[idx] == b'-' || s2[idx] == b'-' {
            eval.indels += 1;
        } else if s1[idx] == s2[idx] {
            eval.matches += 1;
        } else {
            eval.mismatches += 1;
        }
        i += 1;
    }
    eval
}

/// Consensus of two aligned sequences: agreements pass through, a gap on one
/// side defers to the other side's base, and a genuine mismatch is won by
/// whichever side `prefer` names (`1` or `2`) — then gaps are stripped
/// (`C_pair_consensus`, `evaluate.cpp:124`).
///
/// If `trim_overhang`, leading gap-run in `s1` and trailing gap-run in `s2`
/// (the parts where one read "overhangs" past the other) are blanked before
/// gap-stripping, dropping that overhang from the output entirely.
pub fn pair_consensus(s1: &[u8], s2: &[u8], prefer: u8, trim_overhang: bool) -> Vec<u8> {
    assert_eq!(
        s1.len(),
        s2.len(),
        "Aligned strings are not the same length."
    );
    let n = s1.len();
    let mut oseq: Vec<u8> = (0..n)
        .map(|i| {
            if s1[i] == s2[i] {
                s1[i]
            } else if s2[i] == b'-' {
                s1[i]
            } else if s1[i] == b'-' {
                s2[i]
            } else {
                match prefer {
                    1 => s1[i],
                    2 => s2[i],
                    _ => b'N', // reference: "should never happen"
                }
            }
        })
        .collect();

    if trim_overhang {
        for i in 0..n {
            if s1[i] != b'-' {
                break;
            }
            oseq[i] = b'-';
        }
        for i in (0..n).rev() {
            if s2[i] != b'-' {
                break;
            }
            oseq[i] = b'-';
        }
    }

    oseq.into_iter().filter(|&b| b != b'-').collect()
}

/* =========================================================================
Merging denoised forward/reverse read pairs (paired.R: mergePairs)
========================================================================= */

use crate::align::{build_score, nwalign_endsfree};
use crate::dada::{ClusterSummary, RawOutcome};
use crate::sequence::{int2nt, nt2int, rc};
use std::collections::HashMap;

/// `mergePairs`' arguments beyond the per-sample data itself (`paired.R:92`).
#[derive(Clone, Copy, Debug)]
pub struct MergeParams {
    pub min_overlap: u32,
    pub max_mismatch: u32,
    pub trim_overhang: bool,
    /// If true, keep rejected (`accept=false`) pairings in the output too
    /// (`returnRejects`).
    pub return_rejects: bool,
}

impl Default for MergeParams {
    fn default() -> Self {
        MergeParams {
            min_overlap: 12,
            max_mismatch: 0,
            trim_overhang: false,
            return_rejects: false,
        }
    }
}

/// One row of `mergePairs`' output data.frame (`paired.R`'s doc comment lists
/// the reference columns; `propagateCol` extras aren't modeled).
#[derive(Clone, Debug)]
pub struct MergedPair {
    /// The merged sequence (ACGT), or empty if `!accept` (matches the
    /// reference's `ups$sequence[!ups$accept] <- ""`).
    pub sequence: Vec<u8>,
    pub abundance: u32,
    pub forward: usize,
    pub reverse: usize,
    pub nmatch: u32,
    pub nmismatch: u32,
    pub nindel: u32,
    /// `1` or `2` — which side's base won overlap mismatches.
    pub prefer: u8,
    pub accept: bool,
}

/// `dadaX[[i]]$map[derepMap]` for one read: dereplicate, then look up that
/// unique's final cluster — `None` if the unique was "corrected" away
/// (mirrors R's `NA`, `paired.R:120-121`).
fn read_to_cluster(derep_map: &[usize], outcomes: &[RawOutcome]) -> Vec<Option<usize>> {
    derep_map
        .iter()
        .map(|&u| {
            let o = &outcomes[u];
            if o.corrected {
                Some(o.cluster)
            } else {
                None
            }
        })
        .collect()
}

/// Merge one sample's denoised forward/reverse reads (`mergePairs`,
/// `paired.R:92`, `justConcatenate=FALSE` path — concatenation is a rarely
/// used alternative to actually merging and isn't implemented here).
///
/// `derep_f_map`/`derep_r_map` are `derepFastq`'s per-read -> unique-index maps
/// ([`crate::io::Derep::map`]); `outcomes_f`/`outcomes_r` and
/// `clustering_f`/`clustering_r` come from that sample's forward/reverse
/// [`crate::dada::dada_uniques`] runs ([`crate::dada::finalize`]'s return and
/// [`crate::dada::clustering_summary`] respectively).
pub fn merge_pairs(
    derep_f_map: &[usize],
    outcomes_f: &[RawOutcome],
    clustering_f: &[ClusterSummary],
    derep_r_map: &[usize],
    outcomes_r: &[RawOutcome],
    clustering_r: &[ClusterSummary],
    params: &MergeParams,
) -> Vec<MergedPair> {
    assert_eq!(
        derep_f_map.len(),
        derep_r_map.len(),
        "forward/reverse read counts must match"
    );

    let rf = read_to_cluster(derep_f_map, outcomes_f);
    let rr = read_to_cluster(derep_r_map, outcomes_r);

    // Count abundance per (forward, reverse) pairing, preserving first-seen
    // order (R's `unique(pairdf)` preserves the order pairs first appear in,
    // which — since the final sort by abundance is stable — is also the
    // reference's real tie-break for equal-abundance pairings).
    let mut abundance: HashMap<(usize, usize), u32> = HashMap::new();
    let mut order: Vec<(usize, usize)> = Vec::new();
    for (f, r) in rf.iter().zip(rr.iter()) {
        if let (Some(f), Some(r)) = (f, r) {
            let key = (*f, *r);
            let e = abundance.entry(key).or_insert(0);
            if *e == 0 {
                order.push(key);
            }
            *e += 1;
        }
    }

    // Heavily penalize mismatches/gaps to prioritize zero-mismatch merges —
    // the reference's own comment; MATCH=1 either way (`paired.R:161-166`).
    let (match_, mismatch, gap) = if params.max_mismatch == 0 {
        (1, -64, -64)
    } else {
        (1, -8, -8)
    };
    let score = build_score(match_, mismatch);

    let mut out: Vec<MergedPair> = order
        .into_iter()
        .map(|(f, r)| {
            let funqseq = nt2int(&clustering_f[f].sequence);
            let runqseq_rc = nt2int(&rc(&clustering_r[r].sequence));

            // Unbanded (band=-1), ends-free, no separate homopolymer penalty
            // (homo_gap == gap) — `nwalign(x, y, band=-1, ...)`, `paired.R:168`.
            let (al0, al1) = nwalign_endsfree(&funqseq, &runqseq_rc, &score, gap, -1);
            let al0 = int2nt(&al0);
            let al1 = int2nt(&al1);

            let eval = eval_pair(&al0, &al1);
            let prefer: u8 = if clustering_r[r].n0 > clustering_f[f].n0 {
                2
            } else {
                1
            };
            let accept = eval.matches >= params.min_overlap
                && (eval.mismatches + eval.indels) <= params.max_mismatch;
            let sequence = if accept {
                pair_consensus(&al0, &al1, prefer, params.trim_overhang)
            } else {
                Vec::new()
            };

            MergedPair {
                sequence,
                abundance: abundance[&(f, r)],
                forward: f,
                reverse: r,
                nmatch: eval.matches,
                nmismatch: eval.mismatches,
                nindel: eval.indels,
                prefer,
                accept,
            }
        })
        .collect();

    // Sort by abundance descending (stable — R's order() is stable, and this
    // is the tie-break the `order` vec's construction above preserves).
    out.sort_by(|a, b| b.abundance.cmp(&a.abundance));

    if !params.return_rejects {
        out.retain(|m| m.accept);
    }
    out
}
