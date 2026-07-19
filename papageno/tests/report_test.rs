//! `report.rs`'s output writers are pure statistics/JSON logic -- no
//! sequences, no FASTQ, no real data of any kind needed to test them.

use papageno::report::{build_recommendation, write_recommendation, write_trial_log};
use papageno::search::{Objective, TrialResult};
use papageno::trial::SampleTrackStats;

fn sample(
    name: &str,
    input: u32,
    filtered: u32,
    merged: u32,
    non_chimeric: u32,
) -> SampleTrackStats {
    SampleTrackStats {
        name: name.to_string(),
        input,
        filtered,
        denoised_f: filtered,
        denoised_r: filtered,
        merged,
        non_chimeric,
    }
}

fn trial(
    trunc_f: usize,
    trunc_r: usize,
    score: f64,
    per_sample: Vec<SampleTrackStats>,
) -> TrialResult {
    TrialResult {
        trunc_f,
        trunc_r,
        score,
        per_sample,
    }
}

#[test]
fn build_recommendation_computes_mean_stage_ratios() {
    let best = trial(
        140,
        140,
        0.91,
        vec![
            sample("s1", 100, 90, 80, 75),
            sample("s2", 200, 190, 170, 160),
        ],
    );

    let rec = build_recommendation(
        &best,
        true,
        15,
        15,
        2.0,
        2.0,
        12,
        Objective::NonChimericRate,
        42,
        (251, 251),
    );

    assert_eq!(rec.trunc_len_fwd, 140);
    assert_eq!(rec.trunc_len_rev, 140);
    assert_eq!(rec.trim_left_fwd, 15);
    assert_eq!(rec.objective, "non-chimeric-rate");
    assert_eq!(rec.n_trials, 42);
    assert_eq!(rec.read_lengths, (251, 251));
    // mean(90/100, 190/200) = mean(0.9, 0.95) = 0.925
    assert!((rec.stage_breakdown.mean_filtered_over_input - 0.925).abs() < 1e-9);
}

#[test]
fn build_recommendation_merged_rate_objective_label() {
    let best = trial(150, 150, 0.5, vec![sample("s1", 10, 10, 10, 10)]);
    let rec = build_recommendation(
        &best,
        false,
        0,
        0,
        f64::INFINITY,
        f64::INFINITY,
        12,
        Objective::MergedRate,
        1,
        (100, 0),
    );
    assert_eq!(rec.objective, "merged-rate");
    assert!(!rec.paired);
}

#[test]
fn build_recommendation_skips_samples_with_zero_denominator() {
    // A sample with zero input must not contribute a divide-by-zero into
    // the mean -- `mean_ratio` filters it out rather than producing NaN.
    let best = trial(
        140,
        140,
        0.0,
        vec![
            sample("degenerate", 0, 0, 0, 0),
            sample("s2", 100, 50, 50, 50),
        ],
    );
    let rec = build_recommendation(
        &best,
        true,
        0,
        0,
        1.0,
        1.0,
        12,
        Objective::NonChimericRate,
        2,
        (50, 50),
    );
    assert!((rec.stage_breakdown.mean_filtered_over_input - 0.5).abs() < 1e-9);
}

#[test]
fn build_recommendation_all_zero_denominators_gives_zero_not_nan() {
    let best = trial(140, 140, 0.0, vec![sample("degenerate", 0, 0, 0, 0)]);
    let rec = build_recommendation(
        &best,
        true,
        0,
        0,
        1.0,
        1.0,
        12,
        Objective::NonChimericRate,
        1,
        (50, 50),
    );
    assert_eq!(rec.stage_breakdown.mean_filtered_over_input, 0.0);
}

#[test]
fn write_recommendation_and_trial_log_round_trip_through_json() {
    let best = trial(147, 133, 0.9157, vec![sample("s1", 1000, 950, 900, 880)]);
    let rec = build_recommendation(
        &best,
        true,
        15,
        15,
        2.0,
        2.0,
        12,
        Objective::NonChimericRate,
        161,
        (251, 251),
    );

    let rec_path = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    write_recommendation(rec_path.path(), &rec).unwrap();
    let written = std::fs::read_to_string(rec_path.path()).unwrap();
    assert!(written.contains("\"trunc_len_fwd\": 147"));

    let log_path = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    let results = vec![best];
    write_trial_log(log_path.path(), &results).unwrap();
    let written_log = std::fs::read_to_string(log_path.path()).unwrap();
    assert!(written_log.contains("\"score\": 0.9157"));
}

#[test]
fn write_recommendation_to_an_unwritable_path_reports_an_error() {
    let best = trial(140, 140, 0.9, vec![sample("s1", 10, 10, 10, 10)]);
    let rec = build_recommendation(
        &best,
        true,
        0,
        0,
        1.0,
        1.0,
        12,
        Objective::NonChimericRate,
        1,
        (50, 50),
    );
    // A path inside a directory that doesn't exist must surface as an
    // `Err`, not panic -- exercises `write_recommendation`'s `with_context`
    // error path.
    let bad_path = std::path::Path::new("/nonexistent-dir-for-coverage-test/out.json");
    assert!(write_recommendation(bad_path, &rec).is_err());
}

#[test]
fn write_trial_log_to_an_unwritable_path_reports_an_error() {
    let best = trial(140, 140, 0.9, vec![sample("s1", 10, 10, 10, 10)]);
    let bad_path = std::path::Path::new("/nonexistent-dir-for-coverage-test/log.json");
    assert!(write_trial_log(bad_path, &[best]).is_err());
}
