//! Direct edge-case checks for `io.rs`'s reading/dereplication/filtering
//! pipeline -- hand-built FASTQ text and `FastqRecord`s, plus (for the
//! phiX-match branches specifically) short slices of the crate's own
//! already-embedded `PHIX_GENOME` reference constant, not any external real
//! sequencing data.

use papageno_core::io::{
    derep_fastq, filter_pairs, read_fastq, FastqRecord, FilterParams, PHIX_GENOME,
};
use std::io::Write;

fn record(id: &str, seq: &[u8], qual: &[u8]) -> FastqRecord {
    FastqRecord {
        id: id.as_bytes().to_vec(),
        seq: seq.to_vec(),
        qual: qual.to_vec(),
    }
}

#[test]
fn read_fastq_rejects_a_record_with_no_quality_line() {
    // Valid FASTA (no `+`/quality line) parsed as if it might be FASTQ --
    // `needletail` happily parses it, but `read_fastq` must reject the
    // resulting quality-less record with a clear error instead of
    // panicking on the missing quality data.
    let mut f = tempfile::Builder::new()
        .suffix(".fasta")
        .tempfile()
        .unwrap();
    writeln!(f, ">seq1\nACGTACGTACGT").unwrap();
    f.flush().unwrap();
    let err = read_fastq(f.path()).unwrap_err();
    assert!(
        err.to_string().contains("missing quality line"),
        "got: {err}"
    );
}

#[test]
fn derep_fastq_skips_zero_length_reads() {
    let records = vec![
        record("r1", b"ACGT", &[30, 30, 30, 30]),
        record("r2", b"", &[]),
        record("r3", b"ACGT", &[30, 30, 30, 30]),
    ];
    let derep = derep_fastq(&records);
    assert_eq!(derep.uniques.len(), 1);
    assert_eq!(derep.uniques[0].abundance, 2);
    // Only the two non-empty reads get a map entry.
    assert_eq!(derep.map.len(), 2);
}

fn filter_test_records(seq: &[u8], qual_value: u8, n: usize) -> Vec<FastqRecord> {
    (0..n)
        .map(|i| record(&format!("r{i}"), seq, &vec![qual_value; seq.len()]))
        .collect()
}

#[test]
fn filter_pairs_trims_the_right_end_on_both_sides() {
    let fwd = filter_test_records(b"ACGTACGTACGTACGTACGT", 40, 1); // 20bp
    let rev = filter_test_records(b"TTTTTTTTTTTTTTTTTTTT", 40, 1); // 20bp
    let params = FilterParams {
        trim_right: [3, 5],
        rm_phix: [false, false],
        min_len: [1, 1],
        ..FilterParams::default()
    };
    let (out_f, out_r) = filter_pairs(&fwd, &rev, &params);
    assert_eq!(
        out_f[0].seq.len(),
        17,
        "forward should lose 3 bases off the right end"
    );
    assert_eq!(
        out_r[0].seq.len(),
        15,
        "reverse should lose 5 bases off the right end"
    );
}

#[test]
fn filter_pairs_applies_min_q_independently_on_each_side() {
    // trunc_q=0 disables truncQ, so min_q's `> trunc_q` gate is satisfied
    // and the minQ check actually runs. One read has a quality dip (min=3)
    // below min_q=5 -- must be dropped; the other stays clean throughout.
    let low_q_read = record(
        "low",
        b"ACGTACGTACGT",
        &[30, 30, 3, 30, 30, 30, 30, 30, 30, 30, 30, 30],
    );
    let clean_read = record("clean", b"ACGTACGTACGT", &[30; 12]);
    let fwd = vec![low_q_read, clean_read.clone()];
    let rev = vec![clean_read.clone(), clean_read];
    let params = FilterParams {
        trunc_q: [0, 0],
        min_q: [5, 5],
        rm_phix: [false, false],
        min_len: [1, 1],
        ..FilterParams::default()
    };
    let (out_f, _out_r) = filter_pairs(&fwd, &rev, &params);
    assert_eq!(
        out_f.len(),
        1,
        "the pair with a forward quality dip below min_q must be dropped"
    );
    assert_eq!(out_f[0].id, b"clean");
}

#[test]
fn filter_pairs_truncates_at_the_first_low_quality_base() {
    // trunc_q defaults to 2 -- a real quality value at or below that
    // (dada2's `truncQ` default) must actually truncate the read at that
    // position, not just pass through untouched (every other filter test
    // in this crate uses uniformly high-quality synthetic data, which
    // never exercises this default-active step).
    let seq = b"ACGTACGTACGT".to_vec();
    let mut qual = vec![30u8; 12];
    qual[5] = 2; // at-or-below the default truncQ threshold
    let fwd = vec![record("r1", &seq, &qual)];
    let rev = vec![record("r1", &seq, &vec![30u8; 12])];
    let params = FilterParams {
        rm_phix: [false, false],
        min_len: [1, 1],
        ..FilterParams::default()
    };
    let (out_f, _out_r) = filter_pairs(&fwd, &rev, &params);
    assert_eq!(out_f.len(), 1);
    assert_eq!(
        out_f[0].seq.len(),
        5,
        "the forward read must be truncated at the first low-quality base"
    );
}

#[test]
fn filter_pairs_skips_the_phix_screen_entirely_when_disabled_on_both_sides() {
    let fwd = filter_test_records(b"ACGTACGTACGTACGTACGT", 40, 1);
    let rev = filter_test_records(b"TTTTTTTTTTTTTTTTTTTT", 40, 1);
    let params = FilterParams {
        rm_phix: [false, false],
        min_len: [1, 1],
        ..FilterParams::default()
    };
    let (out_f, out_r) = filter_pairs(&fwd, &rev, &params);
    assert_eq!(out_f.len(), 1);
    assert_eq!(out_r.len(), 1);
}

#[test]
fn filter_pairs_skips_the_phix_kmer_scan_for_reads_shorter_than_the_word_size() {
    // A read shorter than the 16-base phiX word size can never contain a
    // full k-mer -- `match_ref_count`'s own early return, reachable here
    // by disabling the length floor (`min_len`) that would otherwise drop
    // such a short read before the phiX step ever sees it.
    let short = b"ACGTACGTAC".to_vec(); // 10bp < WORD_SIZE(16)
    let fwd = vec![record("r1", &short, &vec![40u8; short.len()])];
    let rev = vec![record("r1", &short, &vec![40u8; short.len()])];
    let params = FilterParams {
        rm_phix: [true, true],
        min_len: [1, 1],
        ..FilterParams::default()
    };
    let (out_f, _out_r) = filter_pairs(&fwd, &rev, &params);
    assert_eq!(
        out_f.len(),
        1,
        "a too-short-for-phiX read must simply pass the phiX screen, not be dropped or panic"
    );
}

#[test]
fn filter_pairs_flags_a_genuine_phix_kmer_match() {
    // A real slice of the crate's own embedded phiX reference constant --
    // not external/experimental sequencing data -- used exactly for what
    // it's there for: confirming the phiX screen actually recognizes phiX
    // when it sees it.
    let genome = PHIX_GENOME.trim().as_bytes();
    let snippet: Vec<u8> = genome[100..140].to_vec();
    let clean = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTAC".to_vec(); // 39bp, no phiX content

    let fwd = vec![
        record("phix", &snippet, &vec![40u8; snippet.len()]),
        record("clean", &clean, &vec![40u8; clean.len()]),
    ];
    let rev = vec![
        record("phix", &clean, &vec![40u8; clean.len()]),
        record("clean", &clean, &vec![40u8; clean.len()]),
    ];
    let params = FilterParams {
        rm_phix: [true, false],
        min_len: [1, 1],
        ..FilterParams::default()
    };
    let (out_f, _out_r) = filter_pairs(&fwd, &rev, &params);
    assert_eq!(out_f.len(), 1, "the phiX-derived read must be filtered out");
    assert_eq!(out_f[0].id, b"clean");
}
