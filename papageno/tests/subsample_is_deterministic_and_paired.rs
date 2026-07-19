//! `load_and_subsample` must (a) be deterministic given the same seed, and
//! (b) keep forward/reverse read pairing intact -- the same read indices
//! must be kept on both sides, since a trunc_len search is meaningless if
//! forward read 3 ends up paired with a different reverse read after
//! subsampling.

use papageno::subsample::load_and_subsample;
use std::io::Write;

/// A tiny synthetic paired FASTQ dataset: read `i`'s forward/reverse
/// sequence both start with the marker `FWDi`/`REVi` (as bytes, not a
/// literal `i` -- just an easily distinguishable per-read tag) so a test can
/// confirm pairing survived subsampling without depending on read order.
fn write_fastq(n: usize, tag: &str) -> tempfile::NamedTempFile {
    let mut f = tempfile::Builder::new()
        .suffix(".fastq")
        .tempfile()
        .unwrap();
    for i in 0..n {
        let seq = format!("{tag}{i:04}AAAAAAAAAAAAAAAAAAAAAAAA");
        let qual = "I".repeat(seq.len());
        writeln!(f, "@read{i}\n{seq}\n+\n{qual}").unwrap();
    }
    f.flush().unwrap();
    f
}

#[test]
fn subsampling_is_deterministic_given_the_same_seed() {
    let fwd = write_fastq(200, "FWD");
    let rev = write_fastq(200, "REV");

    let a = load_and_subsample("s1", fwd.path(), rev.path(), 0.3, 42).unwrap();
    let b = load_and_subsample("s1", fwd.path(), rev.path(), 0.3, 42).unwrap();

    assert_eq!(a.fwd.len(), b.fwd.len());
    let ids_a: Vec<_> = a.fwd.iter().map(|r| r.id.clone()).collect();
    let ids_b: Vec<_> = b.fwd.iter().map(|r| r.id.clone()).collect();
    assert_eq!(ids_a, ids_b, "same seed must yield the same subsample");
}

#[test]
fn subsampling_keeps_forward_reverse_pairing_intact() {
    let fwd = write_fastq(200, "FWD");
    let rev = write_fastq(200, "REV");

    let sample = load_and_subsample("s1", fwd.path(), rev.path(), 0.25, 7).unwrap();
    assert_eq!(sample.fwd.len(), sample.rev.len());
    assert!(
        sample.fwd.len() < 200,
        "a 0.25 fraction of 200 reads should actually subsample"
    );

    for (f, r) in sample.fwd.iter().zip(sample.rev.iter()) {
        // Both sides came from the same original read index, so their IDs
        // (`readN`) must match even though their sequences carry different
        // tags (`FWD`/`REV`).
        assert_eq!(
            f.id, r.id,
            "forward/reverse pairing broke during subsampling"
        );
    }
}

#[test]
fn fraction_one_keeps_everything_unsampled() {
    let fwd = write_fastq(50, "FWD");
    let rev = write_fastq(50, "REV");
    let sample = load_and_subsample("s1", fwd.path(), rev.path(), 1.0, 1).unwrap();
    assert_eq!(sample.fwd.len(), 50);
    assert_eq!(sample.rev.len(), 50);
}

#[test]
fn different_samples_get_independent_subsamples_from_one_seed() {
    let fwd1 = write_fastq(200, "FWD");
    let rev1 = write_fastq(200, "REV");
    let fwd2 = write_fastq(200, "FWD");
    let rev2 = write_fastq(200, "REV");

    let a = load_and_subsample("sampleA", fwd1.path(), rev1.path(), 0.3, 42).unwrap();
    let b = load_and_subsample("sampleB", fwd2.path(), rev2.path(), 0.3, 42).unwrap();

    let ids_a: Vec<_> = a.fwd.iter().map(|r| r.id.clone()).collect();
    let ids_b: Vec<_> = b.fwd.iter().map(|r| r.id.clone()).collect();
    assert_ne!(ids_a, ids_b, "two differently-named samples should not draw the identical subsample from one shared top-level seed");
}

#[test]
fn mismatched_forward_reverse_read_counts_is_a_reported_error() {
    let fwd = write_fastq(200, "FWD");
    let rev = write_fastq(199, "REV");
    match load_and_subsample("s1", fwd.path(), rev.path(), 0.5, 1) {
        Ok(_) => panic!("expected an error for mismatched forward/reverse read counts"),
        Err(err) => assert!(
            err.to_string()
                .contains("forward/reverse read counts differ"),
            "got: {err}"
        ),
    }
}

#[test]
fn missing_forward_file_reports_an_error_naming_the_path() {
    let rev = write_fastq(10, "REV");
    let missing = std::path::Path::new("/nonexistent-dir-for-coverage-test/fwd.fastq");
    match load_and_subsample("s1", missing, rev.path(), 0.5, 1) {
        Ok(_) => panic!("expected an error for a missing forward file"),
        Err(err) => assert!(err.to_string().contains("fwd.fastq"), "got: {err}"),
    }
}

#[test]
fn missing_reverse_file_reports_an_error_naming_the_path() {
    let fwd = write_fastq(10, "FWD");
    let missing = std::path::Path::new("/nonexistent-dir-for-coverage-test/rev.fastq");
    match load_and_subsample("s1", fwd.path(), missing, 0.5, 1) {
        Ok(_) => panic!("expected an error for a missing reverse file"),
        Err(err) => assert!(err.to_string().contains("rev.fastq"), "got: {err}"),
    }
}
