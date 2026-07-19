//! CLI argument parsing and the top-level run: load + subsample every
//! sample once, run the deterministic coarse-to-fine grid `trunc_len`
//! search (fine pass at native 1-base resolution by default), write the
//! recommendation (and optionally the full trial log) as JSON.
//!
//! The recommended `trunc_len`/`trim_left`/`max_ee` values feed straight
//! into a production DADA2 run -- the R `filterAndTrim()`/`dada()`, or any
//! DADA2-compatible implementation.
//!
//! Split out of `main.rs` so `run` can be exercised directly by this
//! crate's own tests (constructing an [`Args`] value in-process) rather
//! than only indirectly through a spawned subprocess.

use anyhow::{bail, Context, Result};
use clap::Parser;
use std::path::PathBuf;

use crate::defaults::real_dada_opts;
use crate::report::{build_recommendation, write_recommendation, write_trial_log};
use crate::search::{run_search, FixedParams, Objective, SearchBounds, SearchConfig};
use crate::subsample::load_and_subsample;

/// Search DADA2 `trunc_len` values by actually running the real pipeline
/// (via the `papageno-core` crate) on a subsampled dataset -- scored by real
/// per-sample read-survival statistics, never the denoised sequences.
#[derive(Parser, Debug)]
#[command(version, about)]
pub struct Args {
    /// Forward FASTQ file(s), one per sample (gzip OK).
    #[arg(long, required = true, num_args = 1..)]
    pub fwd: Vec<PathBuf>,

    /// Reverse FASTQ file(s), one per sample, same order as --fwd. Omit for
    /// single-end data.
    #[arg(long, num_args = 1..)]
    pub rev: Vec<PathBuf>,

    /// Sample names, same order as --fwd (default: derived from filenames).
    #[arg(long, num_args = 1..)]
    pub names: Vec<String>,

    /// Expected amplicon length (post-primer-removal), used to derive the
    /// minimum combined trunc_len/overlap feasibility bound.
    #[arg(long)]
    pub amplicon_length: usize,

    /// Forward primer length -- used as a fixed `trimLeft`, not searched.
    #[arg(long, default_value_t = 0)]
    pub primer_fwd_len: usize,

    /// Reverse primer length -- used as a fixed `trimLeft`, not searched.
    #[arg(long, default_value_t = 0)]
    pub primer_rev_len: usize,

    /// Max expected errors, forward reads (fixed, not searched).
    #[arg(long, default_value_t = f64::INFINITY)]
    pub max_ee_fwd: f64,

    /// Max expected errors, reverse reads (fixed, not searched).
    #[arg(long, default_value_t = f64::INFINITY)]
    pub max_ee_rev: f64,

    /// Minimum overlap required by mergePairs.
    #[arg(long, default_value_t = 12)]
    pub min_overlap: u32,

    /// Fraction of read pairs to keep per sample before searching (a lower
    /// fraction means cheaper trials; `1.0` runs the full dataset, useful as
    /// a final confirmation pass at production scale).
    #[arg(long, default_value_t = 0.2)]
    pub fraction: f64,

    /// Lower bound of the trunc_len search range.
    #[arg(long, default_value_t = 0)]
    pub min_trunc: usize,

    /// Upper bound of the trunc_len search range.
    #[arg(long, default_value_t = 300)]
    pub max_trunc: usize,

    /// Coarse (first-pass) grid step, in bases, across the whole declared
    /// range.
    #[arg(long, default_value_t = 10)]
    pub coarse_step: usize,

    /// Fine (refinement-pass) grid step, in bases, within the window around
    /// the coarse best (`--refine-radius`). `1` (the default) searches that
    /// window at native single-base resolution.
    #[arg(long, default_value_t = 1)]
    pub fine_step: usize,

    /// Half-width of the fine pass's window around the coarse best, in
    /// bases, for each of `trunc_f`/`trunc_r`.
    #[arg(long, default_value_t = 15)]
    pub refine_radius: usize,

    /// learnErrors self-consistency rounds during search -- lower than
    /// dada2's production default of 10 is fine here; the chosen trunc_len
    /// should still be re-run through a full DADA2 pipeline (full
    /// `--max-consist`, full dataset) for production output.
    #[arg(long, default_value_t = 5)]
    pub max_consist: usize,

    /// Skip removeBimeraDenovo for extra speed. Forces the objective to
    /// merged-rate (non_chimeric is undefined without chimera detection).
    #[arg(long)]
    pub skip_chimera: bool,

    /// Which statistic to maximize.
    #[arg(long, value_enum, default_value_t = ObjectiveArg::NonChimericRate)]
    pub objective: ObjectiveArg,

    /// RNG seed for subsampling (reproducible given the same inputs).
    #[arg(long, default_value_t = 42)]
    pub seed: u64,

    /// Where to write the recommended parameters (JSON).
    #[arg(long, default_value = "recommended.json")]
    pub out: PathBuf,

    /// Optionally write every evaluated trial's full stats breakdown here
    /// (JSON) -- still pure statistics, useful for diagnosing which stage
    /// (filter/merge/chimera) limits survival for a given candidate.
    #[arg(long)]
    pub trial_log: Option<PathBuf>,
}

#[derive(clap::ValueEnum, Clone, Copy, Debug)]
pub enum ObjectiveArg {
    NonChimericRate,
    MergedRate,
}

pub fn run(args: Args) -> Result<()> {
    let paired = !args.rev.is_empty();
    if paired && args.fwd.len() != args.rev.len() {
        bail!(
            "--fwd and --rev must list the same number of files ({} vs {})",
            args.fwd.len(),
            args.rev.len()
        );
    }
    let names: Vec<String> = if !args.names.is_empty() {
        if args.names.len() != args.fwd.len() {
            bail!(
                "--names must list exactly one name per sample ({} vs {})",
                args.names.len(),
                args.fwd.len()
            );
        }
        args.names.clone()
    } else {
        args.fwd
            .iter()
            .map(|p| {
                p.file_stem()
                    .map(|s| s.to_string_lossy().into_owned())
                    .unwrap_or_else(|| p.display().to_string())
            })
            .collect()
    };

    eprintln!(
        "loading + subsampling {} sample(s) (fraction={})...",
        names.len(),
        args.fraction
    );
    let samples: Vec<_> = names
        .iter()
        .enumerate()
        .map(|(i, name)| {
            let rev_path = if paired { &args.rev[i] } else { &args.fwd[i] };
            load_and_subsample(name, &args.fwd[i], rev_path, args.fraction, args.seed)
        })
        .collect::<Result<Vec<_>>>()
        .context("loading input FASTQ files")?;

    let read_len_fwd = samples
        .iter()
        .map(|s| s.fwd.iter().map(|r| r.seq.len()).max().unwrap_or(0))
        .max()
        .unwrap_or(0);
    let read_len_rev = if paired {
        samples
            .iter()
            .map(|s| s.rev.iter().map(|r| r.seq.len()).max().unwrap_or(0))
            .max()
            .unwrap_or(0)
    } else {
        0
    };
    eprintln!("read lengths: forward={read_len_fwd}, reverse={read_len_rev}");

    let objective = match args.objective {
        ObjectiveArg::NonChimericRate => Objective::NonChimericRate,
        ObjectiveArg::MergedRate => Objective::MergedRate,
    };
    if args.skip_chimera && matches!(objective, Objective::NonChimericRate) {
        bail!("--skip-chimera disables non_chimeric stats; pass --objective merged-rate too");
    }

    let bounds = SearchBounds {
        min_trunc: args.min_trunc,
        max_trunc: args.max_trunc,
        read_len_fwd,
        read_len_rev,
        amplicon_length: args.amplicon_length,
    };
    let fixed = FixedParams {
        trim_left_f: args.primer_fwd_len,
        trim_left_r: args.primer_rev_len,
        max_ee_f: args.max_ee_fwd,
        max_ee_r: args.max_ee_rev,
        min_overlap: args.min_overlap,
        max_consist: args.max_consist,
        compute_chimera: !args.skip_chimera,
        paired,
    };
    let config = SearchConfig {
        coarse_step: args.coarse_step,
        fine_step: args.fine_step,
        refine_radius: args.refine_radius,
        objective,
    };
    let opts = real_dada_opts();

    let mut n_run = 0usize;
    let results = run_search(&samples, &bounds, &fixed, &config, &opts, |r| {
        n_run += 1;
        eprintln!(
            "[{n_run}] trunc_f={} trunc_r={} score={:.4}",
            r.trunc_f, r.trunc_r, r.score
        );
    })?;

    let best = results.iter().max_by(|a, b| a.score.total_cmp(&b.score)).context("no trial candidates were feasible -- widen --min-trunc/--max-trunc or lower --amplicon-length")?;

    let recommendation = build_recommendation(
        best,
        paired,
        args.primer_fwd_len,
        args.primer_rev_len,
        args.max_ee_fwd,
        args.max_ee_rev,
        args.min_overlap,
        objective,
        results.len(),
        (read_len_fwd, read_len_rev),
    );
    write_recommendation(&args.out, &recommendation)?;
    eprintln!("wrote {}", args.out.display());
    eprintln!("recommended: trunc_len_fwd={} trunc_len_rev={} ({} candidates evaluated, best score={:.4})", best.trunc_f, best.trunc_r, results.len(), best.score);

    if let Some(path) = &args.trial_log {
        write_trial_log(path, &results)?;
        eprintln!("wrote {}", path.display());
    }

    Ok(())
}
