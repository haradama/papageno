//! `evaluate_trial` coverage using fully synthetic (non-real) paired-end
//! data -- exercises the happy path (with and without chimera detection)
//! and the degenerate all-filtered-out early return, without depending on
//! real sequencing data or its slower end-to-end scale.

mod common;

use common::synthetic_sample;
use papageno::defaults::real_dada_opts;
use papageno::trial::{evaluate_trial, TrialParams};

#[test]
fn evaluate_trial_happy_path_with_chimera_detection() {
    let samples = vec![
        synthetic_sample("s1", 1, 40, 1),
        synthetic_sample("s2", 2, 40, 1),
    ];
    let opts = real_dada_opts();
    let params = TrialParams {
        trunc_f: 50,
        trunc_r: 50,
        trim_left_f: 0,
        trim_left_r: 0,
        max_ee_f: 5.0,
        max_ee_r: 5.0,
        min_overlap: 12,
        max_consist: 2,
        compute_chimera: true,
    };

    let stats = evaluate_trial(&samples, &params, &opts);

    assert_eq!(stats.len(), 2);
    for s in &stats {
        assert!(
            s.input > 0,
            "input should be nonzero for a real, well-formed sample"
        );
        assert!(
            s.filtered > 0,
            "synthetic high-quality reads should survive filtering"
        );
        assert!(
            s.denoised_f > 0 && s.denoised_r > 0,
            "clustering should retain reads on both sides"
        );
        assert!(
            s.merged > 0,
            "forward/reverse should actually overlap and merge"
        );
        // non_chimeric <= merged always holds, whether or not anything was
        // flagged as chimeric.
        assert!(s.non_chimeric <= s.merged);
    }
}

#[test]
fn evaluate_trial_skip_chimera_mirrors_merged() {
    let samples = vec![synthetic_sample("s1", 3, 40, 1)];
    let opts = real_dada_opts();
    let params = TrialParams {
        trunc_f: 50,
        trunc_r: 50,
        trim_left_f: 0,
        trim_left_r: 0,
        max_ee_f: 5.0,
        max_ee_r: 5.0,
        min_overlap: 12,
        max_consist: 2,
        compute_chimera: false,
    };

    let stats = evaluate_trial(&samples, &params, &opts);

    assert_eq!(stats.len(), 1);
    assert!(stats[0].merged > 0);
    assert_eq!(
        stats[0].non_chimeric, stats[0].merged,
        "skipping chimera detection must mirror merged exactly"
    );
}

#[test]
fn evaluate_trial_all_reads_filtered_out_returns_zeroed_stats() {
    let samples = vec![synthetic_sample("s1", 4, 10, 0)];
    let opts = real_dada_opts();
    // trunc_f/trunc_r far beyond the 50bp synthetic reads: every read fails
    // the "long enough after truncation" filter step, so live_idx is empty
    // for every sample -- the early-return branch in evaluate_trial.
    let params = TrialParams {
        trunc_f: 999,
        trunc_r: 999,
        trim_left_f: 0,
        trim_left_r: 0,
        max_ee_f: 5.0,
        max_ee_r: 5.0,
        min_overlap: 12,
        max_consist: 2,
        compute_chimera: true,
    };

    let stats = evaluate_trial(&samples, &params, &opts);

    assert_eq!(stats.len(), 1);
    assert_eq!(stats[0].input, 10);
    assert_eq!(stats[0].filtered, 0);
    assert_eq!(stats[0].denoised_f, 0);
    assert_eq!(stats[0].merged, 0);
    assert_eq!(stats[0].non_chimeric, 0);
}
