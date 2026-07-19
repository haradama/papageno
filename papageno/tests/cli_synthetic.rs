//! `cli::run` coverage using fully synthetic (non-real) paired-end FASTQ
//! files written to disk -- exercises argument validation, name derivation,
//! the paired happy path (with an optional trial log), and the single-end
//! path, all without depending on real sequencing data.

mod common;

use common::write_synthetic_fastq_pair;
use papageno::cli::{Args, ObjectiveArg};

fn base_args(
    fwd: Vec<std::path::PathBuf>,
    rev: Vec<std::path::PathBuf>,
    out: std::path::PathBuf,
) -> Args {
    Args {
        fwd,
        rev,
        names: vec![],
        amplicon_length: 80,
        primer_fwd_len: 0,
        primer_rev_len: 0,
        max_ee_fwd: 5.0,
        max_ee_rev: 5.0,
        min_overlap: 12,
        fraction: 1.0,
        min_trunc: 45,
        max_trunc: 50,
        coarse_step: 5,
        fine_step: 5,
        refine_radius: 5,
        max_consist: 2,
        skip_chimera: false,
        objective: ObjectiveArg::NonChimericRate,
        seed: 1,
        out,
        trial_log: None,
    }
}

#[test]
fn run_end_to_end_paired_writes_a_recommendation_and_trial_log() {
    let (fwd, rev) = write_synthetic_fastq_pair(11, 40, 1);
    let out = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    let log = tempfile::Builder::new().suffix(".json").tempfile().unwrap();

    let mut args = base_args(
        vec![fwd.path().to_path_buf()],
        vec![rev.path().to_path_buf()],
        out.path().to_path_buf(),
    );
    args.trial_log = Some(log.path().to_path_buf());

    papageno::cli::run(args).expect("end-to-end run over synthetic data should succeed");

    let written = std::fs::read_to_string(out.path()).unwrap();
    assert!(written.contains("\"trunc_len_fwd\""));
    let written_log = std::fs::read_to_string(log.path()).unwrap();
    assert!(written_log.contains("\"score\""));
}

#[test]
fn run_derives_sample_names_from_fwd_filenames_when_names_omitted() {
    let (fwd, rev) = write_synthetic_fastq_pair(12, 40, 1);
    let out = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    let args = base_args(
        vec![fwd.path().to_path_buf()],
        vec![rev.path().to_path_buf()],
        out.path().to_path_buf(),
    );
    assert!(args.names.is_empty());
    papageno::cli::run(args).expect("name derivation from the fwd filename should not fail");
}

#[test]
fn run_accepts_explicit_names_matching_fwd_count() {
    let (fwd, rev) = write_synthetic_fastq_pair(13, 40, 1);
    let out = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    let mut args = base_args(
        vec![fwd.path().to_path_buf()],
        vec![rev.path().to_path_buf()],
        out.path().to_path_buf(),
    );
    args.names = vec!["my-sample".to_string()];
    papageno::cli::run(args).expect("one explicit name for one sample should be accepted");
}

#[test]
fn run_single_end_skips_reverse_entirely() {
    let (fwd, _rev) = write_synthetic_fastq_pair(14, 40, 1);
    let out = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    let mut args = base_args(
        vec![fwd.path().to_path_buf()],
        vec![],
        out.path().to_path_buf(),
    );
    // Single-end feasibility needs the full amplicon covered by trunc_f
    // alone (see `search::single_end_feasible`) -- the synthetic reads are
    // only 50bp, so declare a matching, reachable amplicon length instead
    // of the paired fixture's 80bp.
    args.amplicon_length = 40;
    args.min_trunc = 40;
    args.max_trunc = 50;
    papageno::cli::run(args).expect("single-end run (no --rev) should succeed");
}

#[test]
fn run_rejects_mismatched_fwd_rev_counts() {
    let (fwd, rev) = write_synthetic_fastq_pair(15, 10, 0);
    let out = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    let args = base_args(
        vec![fwd.path().to_path_buf(), fwd.path().to_path_buf()],
        vec![rev.path().to_path_buf()],
        out.path().to_path_buf(),
    );
    let err = papageno::cli::run(args).unwrap_err();
    assert!(
        err.to_string()
            .contains("--fwd and --rev must list the same number of files"),
        "got: {err}"
    );
}

#[test]
fn run_rejects_mismatched_names_count() {
    let (fwd, rev) = write_synthetic_fastq_pair(16, 10, 0);
    let out = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    let mut args = base_args(
        vec![fwd.path().to_path_buf()],
        vec![rev.path().to_path_buf()],
        out.path().to_path_buf(),
    );
    args.names = vec!["a".to_string(), "b".to_string()];
    let err = papageno::cli::run(args).unwrap_err();
    assert!(
        err.to_string()
            .contains("--names must list exactly one name per sample"),
        "got: {err}"
    );
}

#[test]
fn run_rejects_skip_chimera_combined_with_non_chimeric_rate_objective() {
    let (fwd, rev) = write_synthetic_fastq_pair(17, 10, 0);
    let out = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    let mut args = base_args(
        vec![fwd.path().to_path_buf()],
        vec![rev.path().to_path_buf()],
        out.path().to_path_buf(),
    );
    args.skip_chimera = true;
    args.objective = ObjectiveArg::NonChimericRate;
    let err = papageno::cli::run(args).unwrap_err();
    assert!(
        err.to_string()
            .contains("--skip-chimera disables non_chimeric stats"),
        "got: {err}"
    );
}

#[test]
fn run_rejects_a_missing_input_file_with_context() {
    let (fwd, _rev) = write_synthetic_fastq_pair(18, 5, 0);
    let out = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    let missing_rev =
        std::path::PathBuf::from("/nonexistent-dir-for-coverage-test/missing_rev.fastq");
    let args = base_args(
        vec![fwd.path().to_path_buf()],
        vec![missing_rev],
        out.path().to_path_buf(),
    );
    let err = papageno::cli::run(args).unwrap_err();
    assert!(
        err.to_string().contains("loading input FASTQ files"),
        "got: {err}"
    );
}

#[test]
fn run_derives_a_placeholder_name_when_the_fwd_path_has_no_file_stem() {
    let out = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    // `Path::file_stem()` returns `None` for a path terminating in `..` --
    // the name-derivation fallback must use the full path's display string
    // instead of panicking. The path doesn't point at a real file either
    // way, so this run fails downstream at the loading stage -- this test
    // only cares that name derivation itself didn't panic first.
    let no_stem_path = std::path::PathBuf::from("nonexistent-fwd-dir-for-coverage-test/..");
    let args = base_args(vec![no_stem_path], vec![], out.path().to_path_buf());
    let err = papageno::cli::run(args).unwrap_err();
    assert!(
        err.to_string().contains("loading input FASTQ files"),
        "got: {err}"
    );
}

#[test]
fn run_end_to_end_merged_rate_objective_with_chimera_skipped() {
    let (fwd, rev) = write_synthetic_fastq_pair(19, 40, 1);
    let out = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    let mut args = base_args(
        vec![fwd.path().to_path_buf()],
        vec![rev.path().to_path_buf()],
        out.path().to_path_buf(),
    );
    args.objective = ObjectiveArg::MergedRate;
    args.skip_chimera = true;
    papageno::cli::run(args)
        .expect("merged-rate objective with chimera detection skipped should succeed");
    let written = std::fs::read_to_string(out.path()).unwrap();
    assert!(written.contains("\"objective\": \"merged-rate\""));
}

#[test]
fn run_reports_a_clear_error_when_no_trunc_len_candidate_is_feasible() {
    let (fwd, rev) = write_synthetic_fastq_pair(20, 10, 0);
    let out = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    let mut args = base_args(
        vec![fwd.path().to_path_buf()],
        vec![rev.path().to_path_buf()],
        out.path().to_path_buf(),
    );
    // 10_000bp is unreachable given the 50bp synthetic reads -- every
    // trunc_f/trunc_r combination is infeasible, exercising `run_search`'s
    // own `anyhow::ensure!` as surfaced back up through `cli::run`.
    args.amplicon_length = 10_000;
    let err = papageno::cli::run(args).unwrap_err();
    assert!(
        err.to_string()
            .contains("no truncLen candidates are feasible"),
        "got: {err}"
    );
}

#[test]
fn run_reports_an_error_when_the_output_path_is_unwritable() {
    let (fwd, rev) = write_synthetic_fastq_pair(22, 40, 1);
    let bad_out = std::path::PathBuf::from("/nonexistent-dir-for-coverage-test/out.json");
    let args = base_args(
        vec![fwd.path().to_path_buf()],
        vec![rev.path().to_path_buf()],
        bad_out,
    );
    let err = papageno::cli::run(args).unwrap_err();
    assert!(err.to_string().contains("writing"), "got: {err}");
}

#[test]
fn run_reports_an_error_when_the_trial_log_path_is_unwritable() {
    let (fwd, rev) = write_synthetic_fastq_pair(23, 40, 1);
    let out = tempfile::Builder::new().suffix(".json").tempfile().unwrap();
    let mut args = base_args(
        vec![fwd.path().to_path_buf()],
        vec![rev.path().to_path_buf()],
        out.path().to_path_buf(),
    );
    args.trial_log = Some(std::path::PathBuf::from(
        "/nonexistent-dir-for-coverage-test/log.json",
    ));
    let err = papageno::cli::run(args).unwrap_err();
    assert!(err.to_string().contains("writing"), "got: {err}");
}
