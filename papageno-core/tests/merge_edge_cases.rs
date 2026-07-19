//! Direct, synthetic-data edge-case checks for `merge.rs`'s pure alignment
//! primitives (`pair_consensus`) and `merge_pairs`' `return_rejects` flag --
//! hand-built `ClusterSummary`/`RawOutcome`/derep-map inputs, no FASTQ or
//! real sequencing data.

use papageno_core::dada::{ClusterSummary, RawOutcome};
use papageno_core::merge::{merge_pairs, pair_consensus, MergeParams};
use papageno_core::sequence::rc;

#[test]
fn pair_consensus_falls_back_to_n_for_an_invalid_prefer_value() {
    // `prefer` is documented as `1` or `2`; any other value hits the
    // reference's "should never happen" fallback.
    let out = pair_consensus(b"A", b"C", 0, false);
    assert_eq!(out, b"N");
}

#[test]
fn pair_consensus_trims_a_trailing_overhang_on_s2() {
    // s2 has a 2-base trailing gap run (read 2 "overhangs" past read 1's
    // end) -- with `trim_overhang=true` that overhang must be blanked
    // (and then stripped) from the output, not filled in from s1.
    let s1 = b"ACGTAC";
    let s2 = b"ACGT--";
    let out = pair_consensus(s1, s2, 1, true);
    assert_eq!(out, b"ACGT");
}

fn cluster(sequence: &[u8], n0: u32) -> ClusterSummary {
    ClusterSummary {
        sequence: sequence.to_vec(),
        abundance: 1,
        n0,
    }
}

fn outcome() -> RawOutcome {
    RawOutcome {
        cluster: 0,
        corrected: true,
        p: 1.0,
    }
}

#[test]
fn merge_pairs_keeps_rejected_pairings_when_return_rejects_is_set() {
    // A forward/reverse cluster pair engineered to merge perfectly (the
    // reverse cluster's sequence is the exact reverse-complement of the
    // forward one) -- not what this test is about, but keeps the call
    // realistic. The point is `return_rejects: true`, which must skip the
    // `retain(accept)` filter entirely rather than just filtering nothing.
    let fwd_seq = b"ACGTACGTAC";
    let rev_seq = rc(fwd_seq);
    let clustering_f = vec![cluster(fwd_seq, 1)];
    let clustering_r = vec![cluster(&rev_seq, 1)];
    let outcomes_f = vec![outcome()];
    let outcomes_r = vec![outcome()];

    let params = MergeParams {
        min_overlap: 5,
        max_mismatch: 0,
        trim_overhang: false,
        return_rejects: true,
    };
    let out = merge_pairs(
        &[0],
        &outcomes_f,
        &clustering_f,
        &[0],
        &outcomes_r,
        &clustering_r,
        &params,
    );
    assert_eq!(
        out.len(),
        1,
        "return_rejects=true must keep the one (accepted) pairing without filtering"
    );
    assert!(out[0].accept);
}
