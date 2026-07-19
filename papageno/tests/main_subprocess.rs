//! `main.rs` itself is now just CLI-arg parsing plus a call into
//! `cli::run` (see `cli.rs`, exercised directly and extensively by
//! `cli_synthetic.rs`) -- this test's only job is to actually invoke the
//! compiled binary once, end-to-end, over synthetic (non-real) data, so
//! `main()`'s own couple of lines run for real too.

mod common;

use common::write_synthetic_fastq_pair;
use std::process::Command;

#[test]
fn compiled_binary_runs_end_to_end_over_synthetic_data() {
    let (fwd, rev) = write_synthetic_fastq_pair(21, 40, 1);
    let out = tempfile::Builder::new().suffix(".json").tempfile().unwrap();

    let status = Command::new(env!("CARGO_BIN_EXE_papageno"))
        .args([
            "--fwd",
            fwd.path().to_str().unwrap(),
            "--rev",
            rev.path().to_str().unwrap(),
            "--amplicon-length",
            "80",
            "--min-trunc",
            "45",
            "--max-trunc",
            "50",
            "--coarse-step",
            "5",
            "--fine-step",
            "5",
            "--refine-radius",
            "5",
            "--max-consist",
            "2",
            "--fraction",
            "1.0",
            "--out",
            out.path().to_str().unwrap(),
        ])
        .status()
        .expect("spawning the compiled papageno binary should succeed");

    assert!(status.success(), "papageno binary exited with {status}");
    let written = std::fs::read_to_string(out.path()).unwrap();
    assert!(written.contains("\"trunc_len_fwd\""));
}
