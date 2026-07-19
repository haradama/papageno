//! Search-space constraint derivation and a deterministic coarse-to-fine
//! grid search over `(trunc_f, trunc_r)`: a coarse exhaustive pass across
//! the whole declared range, then a fine exhaustive pass (at native 1-base
//! resolution by default) confined to a window around the coarse best.
//! Fully reproducible -- no RNG, no sampler -- so the same input always
//! yields the same recommendation.
//!
//! Every candidate runs an independent, cold-started `learn_errors` call, so
//! candidates carry no ordering dependency on one another; both passes
//! evaluate the whole candidate list in one flat `rayon` parallel sweep
//! (see below).

use crate::subsample::SampleReads;
use crate::trial::{evaluate_trial, SampleTrackStats, TrialParams};
use papageno_core::dada::DadaOpts;
use rayon::prelude::*;
use serde::Serialize;
use std::collections::HashMap;
use std::sync::Mutex;

/// How to score one trial's per-sample stats into a single scalar to
/// maximize. Both variants are pure statistics (per-sample read counts) --
/// never sequences.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Objective {
    /// `mean(non_chimeric / input)` -- matches the reference tool's own
    /// objective, the standard dada2 tutorial "fraction of reads retained
    /// to a non-chimeric ASV" metric.
    NonChimericRate,
    /// `mean(merged / filtered)` -- skips chimera's (mild, less
    /// `trunc_len`-sensitive) contribution and isolates the stage most
    /// directly controlled by the `trunc_len` choice: whether the two
    /// truncated reads still overlap enough to merge at all.
    MergedRate,
}

impl Objective {
    pub fn score(&self, stats: &[SampleTrackStats]) -> f64 {
        let ratios: Vec<f64> = stats
            .iter()
            .filter_map(|s| match self {
                Objective::NonChimericRate => {
                    if s.input == 0 {
                        None
                    } else {
                        Some(s.non_chimeric as f64 / s.input as f64)
                    }
                }
                Objective::MergedRate => {
                    if s.filtered == 0 {
                        None
                    } else {
                        Some(s.merged as f64 / s.filtered as f64)
                    }
                }
            })
            .collect();
        if ratios.is_empty() {
            0.0
        } else {
            ratios.iter().sum::<f64>() / ratios.len() as f64
        }
    }
}

/// Fixed (non-searched) parameters shared by every trial in a run.
#[derive(Clone, Copy, Debug)]
pub struct FixedParams {
    pub trim_left_f: usize,
    pub trim_left_r: usize,
    pub max_ee_f: f64,
    pub max_ee_r: f64,
    pub min_overlap: u32,
    pub max_consist: usize,
    pub compute_chimera: bool,
    pub paired: bool,
}

#[derive(Clone, Debug)]
pub struct SearchBounds {
    pub min_trunc: usize,
    pub max_trunc: usize,
    pub read_len_fwd: usize,
    pub read_len_rev: usize,
    pub amplicon_length: usize,
}

/// One evaluated candidate, kept around for the full trial log / diagnosis.
#[derive(Clone, Debug, Serialize)]
pub struct TrialResult {
    pub trunc_f: usize,
    pub trunc_r: usize,
    pub score: f64,
    pub per_sample: Vec<SampleTrackStats>,
}

/// Feasible `trunc_r` bounds for a given `trunc_f`, derived from the
/// requirement that -- after both primers are trimmed off -- the remaining
/// forward+reverse bases must together be able to reach across the
/// declared amplicon length. Because dada2's `truncLen` is measured from the
/// *original* (pre-`trimLeft`) read position, the usable length on each side
/// is `trunc - trim_left`. Returns `None` if no `trunc_r` in `[min_trunc,
/// bounds.max_trunc]` can satisfy the constraint.
///
/// **Does *not* additionally require `min_overlap` bases of margin here.**
/// An earlier version required `usable_f + usable_r >= amplicon_length +
/// min_overlap`, treating the declared amplicon length as an exact
/// per-read constant and pruning away anything without a full designed-in
/// overlap margin against it. That excluded real, working configurations:
/// validated directly against real production data (35 real samples,
/// `amplicon_length=250`, `trim_left=15/15`, `min_overlap=12`),
/// `trunc_len_fwd=trunc_len_rev=140` -- `usable_f+usable_r` exactly `250`,
/// i.e. *zero* margin under the old formula, so the old pruning rejected it
/// outright -- actually outperformed every candidate the (wrongly)
/// constrained search could find (mean per-sample non-chimeric retention
/// 0.9102 vs. the constrained search's best of 0.9042). Root cause: real
/// amplicon lengths vary per read around the nominal declared value, and
/// `mergePairs`' own real alignment-based check (the actual runtime
/// `--min-overlap` enforcement in `evaluate_trial`/`merge_pairs`, entirely
/// separate from this pruning heuristic and unchanged by this fix) already
/// verifies genuine overlap directly from the real sequences -- baking a
/// second, cruder length-arithmetic margin into the search's pruning step
/// on top of that real check only threw away good candidates without
/// preventing anything the real check wouldn't already reject on its own.
pub fn feasible_trunc_r_range(
    trunc_f: usize,
    bounds: &SearchBounds,
    fixed: &FixedParams,
    min_trunc: usize,
) -> Option<(usize, usize)> {
    let usable_f = trunc_f.saturating_sub(fixed.trim_left_f);
    let needed = bounds.amplicon_length;
    let usable_r_needed = needed.saturating_sub(usable_f);
    let min_r = (usable_r_needed + fixed.trim_left_r).max(min_trunc);
    let max_r = bounds.max_trunc.min(bounds.read_len_rev);
    if min_r > max_r {
        None
    } else {
        Some((min_r, max_r))
    }
}

/// Single-end feasibility check: after `trim_left_f` is removed, the
/// remaining read must cover the full amplicon on its own (no second read
/// to fill the rest).
pub fn single_end_feasible(trunc_f: usize, trim_left_f: usize, amplicon_length: usize) -> bool {
    trunc_f.saturating_sub(trim_left_f) >= amplicon_length
}

/// The lowest `trunc_f`/`trunc_r` candidate the search will ever try.
/// `truncLen=0` is dada2's own sentinel for "truncation disabled", not a
/// literal zero-length read (`FilterParams::default`'s doc comment) --
/// excluded so it's never misread as a length by the search.
fn min_searched_trunc(min_trunc: usize) -> usize {
    min_trunc.max(1)
}

/// Every feasible `(trunc_f, trunc_r)` pair with `trunc_f` ranging over
/// `[trunc_f_min, trunc_f_max]` at the given `step`, respecting
/// `bounds`/`fixed`'s constraints. For single-end data, `trunc_r` is always
/// `0` and the only constraint is `trunc_f - trim_left_f >=
/// amplicon_length`.
///
/// **`trunc_f_min`/`trunc_f_max` govern only which `trunc_f` values get
/// tried -- `bounds` itself must always be the true, global search bounds**
/// (never a narrowed window), since `trunc_r`'s own feasible floor/ceiling
/// is computed from `bounds.min_trunc`/`bounds.max_trunc`/`bounds.read_len_rev`
/// directly. An earlier version conflated these by passing a *narrowed*
/// `SearchBounds` (whatever window of `trunc_f` values a fine pass wanted
/// to try) as `bounds` too -- which meant `trunc_r`'s floor/ceiling got
/// computed from that same narrow, `trunc_f`-window-specific range instead
/// of the real global range, silently shifting every fine-pass candidate's
/// `trunc_r` into the wrong ballpark entirely (e.g. a window around
/// `trunc_f=190` produced only `trunc_r` values near `185-195`, nowhere
/// near the coarse pass's own actual best `trunc_r`) -- so the fine pass's
/// own `trunc_r`-window filter in `run_search` silently rejected every
/// single candidate it generated. Caught by a dedicated test
/// (`tests/search_synthetic.rs`) asserting the fine pass adds genuinely new
/// candidates, not just by manual inspection.
pub fn grid_candidates(
    bounds: &SearchBounds,
    fixed: &FixedParams,
    step: usize,
    trunc_f_min: usize,
    trunc_f_max: usize,
) -> Vec<(usize, usize)> {
    let max_f = trunc_f_max.min(bounds.read_len_fwd);
    let mut out = Vec::new();
    // `min_searched_trunc` keeps the very first candidate at least `1`,
    // never the truncLen=0 "disabled" sentinel, even when `trunc_f_min`
    // itself is left at its default of `0`.
    let mut trunc_f = min_searched_trunc(trunc_f_min);
    while trunc_f <= max_f {
        if fixed.paired {
            if let Some((min_r, max_r)) =
                feasible_trunc_r_range(trunc_f, bounds, fixed, min_searched_trunc(bounds.min_trunc))
            {
                let mut trunc_r = min_r;
                // Round up to the nearest global multiple of `step` (not
                // just relative to this call's own `min_r`) so a fine
                // pass's tighter window lands on the same grid-aligned
                // candidates the coarse pass would have used at that step.
                let rem = trunc_r % step;
                if rem != 0 {
                    trunc_r += step - rem;
                }
                while trunc_r <= max_r {
                    out.push((trunc_f, trunc_r));
                    trunc_r += step;
                }
            }
        } else if single_end_feasible(trunc_f, fixed.trim_left_f, bounds.amplicon_length) {
            out.push((trunc_f, 0));
        }
        trunc_f += step;
    }
    out
}

/// Evaluates one candidate, using the cache when possible.
///
/// `cache` is a `Mutex` (not a plain `&mut HashMap`) because `run_search`
/// now evaluates every candidate in both the coarse and fine passes
/// concurrently via `rayon` -- distinct `(trunc_f, trunc_r)` candidates
/// never collide on the same cache key by construction (each pair appears
/// once in the candidate list), so contention here is limited to
/// occasional cross-pass cache hits (a fine-pass candidate that happened
/// to also be a coarse-pass grid point), never a real bottleneck next to a
/// multi-second pipeline run.
fn evaluate_candidate(
    trunc_f: usize,
    trunc_r: usize,
    samples: &[SampleReads],
    fixed: &FixedParams,
    opts: &DadaOpts,
    objective: Objective,
    cache: &Mutex<HashMap<(usize, usize), (f64, Vec<SampleTrackStats>)>>,
) -> TrialResult {
    if let Some(cached) = cache.lock().unwrap().get(&(trunc_f, trunc_r)) {
        let (score, per_sample) = cached.clone();
        return TrialResult {
            trunc_f,
            trunc_r,
            score,
            per_sample,
        };
    }
    let params = TrialParams {
        trunc_f,
        trunc_r,
        trim_left_f: fixed.trim_left_f,
        trim_left_r: fixed.trim_left_r,
        max_ee_f: fixed.max_ee_f,
        max_ee_r: fixed.max_ee_r,
        min_overlap: fixed.min_overlap,
        max_consist: fixed.max_consist,
        compute_chimera: fixed.compute_chimera,
    };
    let per_sample = evaluate_trial(samples, &params, opts);
    let score = objective.score(&per_sample);
    cache
        .lock()
        .unwrap()
        .insert((trunc_f, trunc_r), (score, per_sample.clone()));
    TrialResult {
        trunc_f,
        trunc_r,
        score,
        per_sample,
    }
}

/// Coarse-to-fine grid search: a wide-step exhaustive pass across the whole
/// declared range, then a narrow-step exhaustive pass confined to a window
/// around the coarse best. `fine_step=1` (the default, see `main.rs`)
/// searches that window at native 1-base resolution.
pub struct SearchConfig {
    pub coarse_step: usize,
    pub fine_step: usize,
    /// Half-width (in bases) of the fine pass's window around the coarse
    /// best, on each side, for each of `trunc_f`/`trunc_r`.
    pub refine_radius: usize,
    pub objective: Objective,
}

/// Runs every candidate in `candidates` through [`evaluate_candidate`]
/// concurrently via `rayon`, reporting each result to `on_trial` as it
/// completes and returning results in the *same order as `candidates`*
/// (`rayon`'s `par_iter().map().collect()` always preserves input order,
/// regardless of which candidate happens to finish first) -- so this stays
/// fully deterministic run to run even though completion order (and hence
/// `on_trial`'s call order) isn't.
///
/// Each candidate's own trial is already internally cross-sample-parallel
/// (`evaluate_trial`, plus `learn_errors`'s own per-round cross-sample
/// parallelism, plus per-raw comparison parallelism further inside
/// `dada_uniques`) -- this adds a *fourth*, outermost layer on the same
/// `rayon` global thread pool. That's deliberately not four separately
/// sized thread pools: `rayon`'s single work-stealing pool handles nested
/// `par_iter` calls safely by construction (a nested call just enqueues
/// more work for whichever thread is next free), so stacking layers here
/// only ever adds available work to steal, never a risk of oversubscribing
/// OS threads or deadlocking.
fn evaluate_candidates_parallel(
    candidates: &[(usize, usize)],
    samples: &[SampleReads],
    fixed: &FixedParams,
    opts: &DadaOpts,
    objective: Objective,
    cache: &Mutex<HashMap<(usize, usize), (f64, Vec<SampleTrackStats>)>>,
    on_trial: &Mutex<impl FnMut(&TrialResult) + Send>,
) -> Vec<TrialResult> {
    candidates
        .par_iter()
        .map(|&(trunc_f, trunc_r)| {
            let result =
                evaluate_candidate(trunc_f, trunc_r, samples, fixed, opts, objective, cache);
            (on_trial.lock().unwrap())(&result);
            result
        })
        .collect()
}

pub fn run_search(
    samples: &[SampleReads],
    bounds: &SearchBounds,
    fixed: &FixedParams,
    config: &SearchConfig,
    opts: &DadaOpts,
    on_trial: impl FnMut(&TrialResult) + Send,
) -> anyhow::Result<Vec<TrialResult>> {
    let cache: Mutex<HashMap<(usize, usize), (f64, Vec<SampleTrackStats>)>> =
        Mutex::new(HashMap::new());
    let on_trial = Mutex::new(on_trial);

    let coarse = grid_candidates(
        bounds,
        fixed,
        config.coarse_step,
        bounds.min_trunc,
        bounds.max_trunc,
    );
    anyhow::ensure!(
        !coarse.is_empty(),
        "no truncLen candidates are feasible in this range -- widen --min-trunc/--max-trunc or lower --amplicon-length"
    );
    let mut results = evaluate_candidates_parallel(
        &coarse,
        samples,
        fixed,
        opts,
        config.objective,
        &cache,
        &on_trial,
    );

    if let Some(best) = results
        .iter()
        .max_by(|a, b| a.score.total_cmp(&b.score))
        .cloned()
    {
        // `bounds` stays the true global bounds here -- only the `trunc_f`
        // range being iterated narrows to a window around the coarse best
        // (see `grid_candidates`'s doc for why conflating the two was a bug).
        let trunc_f_min = best
            .trunc_f
            .saturating_sub(config.refine_radius)
            .max(bounds.min_trunc);
        let trunc_f_max = (best.trunc_f + config.refine_radius).min(bounds.max_trunc);
        let fine: Vec<(usize, usize)> =
            grid_candidates(bounds, fixed, config.fine_step, trunc_f_min, trunc_f_max)
                .into_iter()
                // Restrict trunc_r to the same refine window too -- the coarse
                // pass's own feasibility bound can otherwise let it range much
                // wider than intended for a "local refinement" window.
                .filter(|&(_, trunc_r)| {
                    best.trunc_r.saturating_sub(config.refine_radius) <= trunc_r
                        && trunc_r <= best.trunc_r + config.refine_radius
                })
                .collect();

        results.extend(evaluate_candidates_parallel(
            &fine,
            samples,
            fixed,
            opts,
            config.objective,
            &cache,
            &on_trial,
        ));
    }

    Ok(results)
}
