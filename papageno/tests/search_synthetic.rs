//! `search.rs` coverage: pure constraint/scoring functions get direct
//! table-driven checks; `run_search`'s full coarse-to-fine orchestration
//! (grid generation, caching, parallel evaluation, the `on_trial` callback,
//! and the empty-candidate error path) is exercised end-to-end against
//! fully synthetic (non-real) paired-end data, kept small enough to stay
//! fast under coverage instrumentation.

mod common;

use common::synthetic_sample;
use papageno::defaults::real_dada_opts;
use papageno::search::{
    grid_candidates, run_search, FixedParams, Objective, SearchBounds, SearchConfig,
};
use papageno::trial::SampleTrackStats;
use std::sync::Mutex;

fn stats(input: u32, filtered: u32, merged: u32, non_chimeric: u32) -> SampleTrackStats {
    SampleTrackStats {
        name: "s".to_string(),
        input,
        filtered,
        denoised_f: filtered,
        denoised_r: filtered,
        merged,
        non_chimeric,
    }
}

#[test]
fn objective_non_chimeric_rate_averages_per_sample_ratios() {
    let stats_list = vec![stats(100, 90, 80, 75), stats(200, 190, 170, 160)];
    // mean(75/100, 160/200) = mean(0.75, 0.8) = 0.775
    assert!((Objective::NonChimericRate.score(&stats_list) - 0.775).abs() < 1e-9);
}

#[test]
fn objective_merged_rate_averages_per_sample_ratios() {
    let stats_list = vec![stats(100, 90, 80, 75), stats(200, 190, 170, 160)];
    let expected = (80.0f64 / 90.0 + 170.0 / 190.0) / 2.0;
    assert!((Objective::MergedRate.score(&stats_list) - expected).abs() < 1e-9);
}

#[test]
fn objective_score_ignores_zero_denominator_samples() {
    let stats_list = vec![stats(0, 0, 0, 0), stats(100, 50, 50, 50)];
    assert!((Objective::NonChimericRate.score(&stats_list) - 0.5).abs() < 1e-9);
    assert!((Objective::MergedRate.score(&stats_list) - 1.0).abs() < 1e-9);
}

#[test]
fn objective_score_all_zero_denominators_is_zero_not_nan() {
    let stats_list = vec![stats(0, 0, 0, 0)];
    assert_eq!(Objective::NonChimericRate.score(&stats_list), 0.0);
    assert_eq!(Objective::MergedRate.score(&stats_list), 0.0);
}

#[test]
fn objective_score_empty_stats_is_zero() {
    assert_eq!(Objective::NonChimericRate.score(&[]), 0.0);
}

fn fixed_paired() -> FixedParams {
    FixedParams {
        trim_left_f: 0,
        trim_left_r: 0,
        max_ee_f: 5.0,
        max_ee_r: 5.0,
        min_overlap: 12,
        max_consist: 2,
        compute_chimera: true,
        paired: true,
    }
}

#[test]
fn grid_candidates_paired_covers_the_feasible_trunc_r_window_at_step() {
    let bounds = SearchBounds {
        min_trunc: 45,
        max_trunc: 50,
        read_len_fwd: 50,
        read_len_rev: 50,
        amplicon_length: 80,
    };
    let candidates = grid_candidates(
        &bounds,
        &fixed_paired(),
        5,
        bounds.min_trunc,
        bounds.max_trunc,
    );
    assert!(!candidates.is_empty());
    for &(trunc_f, trunc_r) in &candidates {
        assert!((45..=50).contains(&trunc_f));
        assert!(
            (45..=50).contains(&trunc_r),
            "trunc_r={trunc_r} should fall within the feasible window at this step"
        );
    }
}

#[test]
fn grid_candidates_single_end_only_keeps_amplicon_covering_lengths() {
    let bounds = SearchBounds {
        min_trunc: 200,
        max_trunc: 270,
        read_len_fwd: 270,
        read_len_rev: 0,
        amplicon_length: 250,
    };
    let fixed = FixedParams {
        paired: false,
        ..fixed_paired()
    };
    let candidates = grid_candidates(&bounds, &fixed, 10, bounds.min_trunc, bounds.max_trunc);
    assert!(!candidates.is_empty());
    for &(trunc_f, trunc_r) in &candidates {
        assert_eq!(trunc_r, 0, "single-end candidates always carry trunc_r=0");
        assert!(
            trunc_f >= 250,
            "trunc_f={trunc_f} must cover the full amplicon on its own"
        );
    }
}

#[test]
fn grid_candidates_rounds_trunc_r_up_to_the_nearest_global_step_multiple() {
    // trunc_f=50, trim_left=0, amplicon_length=80 -> usable_r_needed=30, so
    // the raw feasible floor for trunc_r is 30 -- not a multiple of a
    // step=7 grid. `grid_candidates` must round that up to the nearest
    // global multiple of `step` (35, not 30) rather than starting exactly
    // at the raw feasible floor.
    let bounds = SearchBounds {
        min_trunc: 1,
        max_trunc: 50,
        read_len_fwd: 50,
        read_len_rev: 50,
        amplicon_length: 80,
    };
    let candidates = grid_candidates(&bounds, &fixed_paired(), 7, 50, 50);
    let trunc_rs: Vec<usize> = candidates.iter().map(|&(_, r)| r).collect();
    assert_eq!(
        trunc_rs,
        vec![35, 42, 49],
        "first candidate must be rounded up from the raw floor of 30 to the next multiple of 7"
    );
}

#[test]
fn grid_candidates_empty_when_nothing_is_feasible() {
    let bounds = SearchBounds {
        min_trunc: 1,
        max_trunc: 10,
        read_len_fwd: 10,
        read_len_rev: 10,
        amplicon_length: 250,
    };
    let candidates = grid_candidates(
        &bounds,
        &fixed_paired(),
        1,
        bounds.min_trunc,
        bounds.max_trunc,
    );
    assert!(candidates.is_empty());
}

#[test]
fn run_search_reports_a_clear_error_when_no_candidate_is_feasible() {
    // No pipeline ever runs here: `grid_candidates` comes back empty before
    // `run_search` ever touches `samples`, so an empty slice is fine.
    let bounds = SearchBounds {
        min_trunc: 1,
        max_trunc: 10,
        read_len_fwd: 10,
        read_len_rev: 10,
        amplicon_length: 250,
    };
    let config = SearchConfig {
        coarse_step: 1,
        fine_step: 1,
        refine_radius: 2,
        objective: Objective::NonChimericRate,
    };
    let opts = real_dada_opts();
    let err = run_search(&[], &bounds, &fixed_paired(), &config, &opts, |_| {}).unwrap_err();
    assert!(
        err.to_string()
            .contains("no truncLen candidates are feasible"),
        "got: {err}"
    );
}

#[test]
fn run_search_runs_coarse_then_fine_and_reports_every_trial() {
    let samples = vec![synthetic_sample("s1", 5, 40, 1)];
    let bounds = SearchBounds {
        min_trunc: 45,
        max_trunc: 50,
        read_len_fwd: 50,
        read_len_rev: 50,
        amplicon_length: 80,
    };
    let config = SearchConfig {
        coarse_step: 5,
        fine_step: 1,
        refine_radius: 2,
        objective: Objective::NonChimericRate,
    };
    let opts = real_dada_opts();
    let seen = Mutex::new(Vec::new());
    let results = run_search(&samples, &bounds, &fixed_paired(), &config, &opts, |r| {
        seen.lock().unwrap().push((r.trunc_f, r.trunc_r));
    })
    .unwrap();

    assert!(!results.is_empty());
    assert_eq!(
        seen.lock().unwrap().len(),
        results.len(),
        "on_trial must fire exactly once per returned result"
    );
    for r in &results {
        assert_eq!(r.per_sample.len(), samples.len());
        assert!(r.score >= 0.0 && r.score <= 1.0);
    }
    // The fine pass must have added at least one candidate beyond the
    // coarse pass's own grid (native step=1 refinement around the coarse
    // best) -- guards against the "fine pass silently rejects everything"
    // regression.
    let coarse_only = grid_candidates(
        &bounds,
        &fixed_paired(),
        config.coarse_step,
        bounds.min_trunc,
        bounds.max_trunc,
    );
    assert!(
        results.len() > coarse_only.len(),
        "fine pass should add genuinely new candidates"
    );
}

#[test]
fn run_search_reuses_the_cache_when_coarse_and_fine_windows_coincide() {
    // A fine-pass window that exactly reproduces the coarse grid (same
    // step, `refine_radius` wide enough to cover the whole bounded range
    // regardless of which candidate won) means every fine candidate is
    // already cached -- `results.len()` still grows (results are appended
    // per-pass, not deduplicated) but every duplicate key must carry the
    // identical score, exercising `evaluate_candidate`'s cache-hit branch.
    let samples = vec![synthetic_sample("s1", 6, 40, 1)];
    let bounds = SearchBounds {
        min_trunc: 48,
        max_trunc: 50,
        read_len_fwd: 50,
        read_len_rev: 50,
        amplicon_length: 80,
    };
    let config = SearchConfig {
        coarse_step: 1,
        fine_step: 1,
        refine_radius: 5,
        objective: Objective::MergedRate,
    };
    let opts = real_dada_opts();
    let results = run_search(&samples, &bounds, &fixed_paired(), &config, &opts, |_| {}).unwrap();

    let mut by_key: std::collections::HashMap<(usize, usize), f64> =
        std::collections::HashMap::new();
    for r in &results {
        if let Some(&prev) = by_key.get(&(r.trunc_f, r.trunc_r)) {
            assert_eq!(
                prev, r.score,
                "cached and freshly-evaluated results for the same candidate must agree exactly"
            );
        }
        by_key.insert((r.trunc_f, r.trunc_r), r.score);
    }
    assert!(
        results.len() > by_key.len(),
        "the coarse/fine windows should genuinely coincide here, producing cache hits"
    );
}
