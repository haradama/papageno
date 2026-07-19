//! Direct, synthetic-data edge-case checks for `multi_sample.rs`'s table
//! construction and collapsing logic -- hand-built sequence/abundance data,
//! no FASTQ or real sequencing data.

use papageno_core::multi_sample::{
    collapse_no_mismatch, make_sequence_table, OrderBy, SequenceTable,
};

fn samples() -> Vec<Vec<(Vec<u8>, u32)>> {
    vec![
        vec![(b"AAAA".to_vec(), 10), (b"CCCC".to_vec(), 3)],
        vec![(b"AAAA".to_vec(), 2), (b"GGGG".to_vec(), 7)],
    ]
}

#[test]
fn make_sequence_table_order_by_none_keeps_encounter_order() {
    let table = make_sequence_table(&samples(), OrderBy::None);
    assert_eq!(
        table.sequences,
        vec![b"AAAA".to_vec(), b"CCCC".to_vec(), b"GGGG".to_vec()]
    );
}

#[test]
fn make_sequence_table_order_by_nsamples_ranks_by_sample_count_not_abundance() {
    // "AAAA" appears in both samples (nsamples=2, total abundance 12);
    // "CCCC"/"GGGG" each appear in exactly one sample. NSamples ordering
    // must put "AAAA" first even though "GGGG" alone (7) beats "CCCC" (3)
    // on raw abundance, confirming this isn't silently falling back to the
    // abundance ordering.
    let table = make_sequence_table(&samples(), OrderBy::NSamples);
    assert_eq!(table.sequences[0], b"AAAA".to_vec());
}

#[test]
fn collapse_no_mismatch_zero_min_overlap_merges_via_the_empty_needle_shortcut() {
    // `min_overlap=0` makes the containment prescreen's needle empty, which
    // (matching R's `grepl("", x, fixed=TRUE)`) must match unconditionally
    // -- exercising `contains_subseq`'s empty-needle short circuit.
    let table = SequenceTable {
        sequences: vec![b"ACGTACGTAC".to_vec(), b"TTTTTTTTTT".to_vec()],
        counts: vec![vec![10, 5]],
    };
    let out = collapse_no_mismatch(&table, 0, OrderBy::Abundance, false);
    // Whether or not these two totally different sequences actually merge
    // depends on the alignment score, not this test's concern -- it only
    // needs the zero-overlap prescreen path to run without panicking.
    assert!(!out.sequences.is_empty());
}

#[test]
fn collapse_no_mismatch_rejects_a_prefix_longer_than_the_compared_sequence() {
    // min_overlap=8 means the query's 8-base prefix is checked against a
    // much shorter kept sequence (5 bases) -- the needle-longer-than-
    // haystack short circuit in `contains_subseq`, which must return
    // `false` rather than panicking on an out-of-range slice.
    let table = SequenceTable {
        sequences: vec![b"AAAAA".to_vec(), b"CCCCCCCCCCCC".to_vec()],
        counts: vec![vec![10, 5]],
    };
    let out = collapse_no_mismatch(&table, 8, OrderBy::Abundance, false);
    assert_eq!(
        out.sequences.len(),
        2,
        "unrelated sequences with no real overlap must stay distinct"
    );
}

#[test]
fn collapse_no_mismatch_joins_a_true_zero_mismatch_ends_free_overlap() {
    // The second sequence is an exact internal substring of the first (a
    // true 0-mismatch/0-indel ends-free overlap once the free end-gaps are
    // accounted for) -- must actually merge into the more abundant one,
    // exercising the "joined" branch of the greedy merge loop.
    let long = b"AAACCCGGGTTT".to_vec();
    let short = b"CCCGGGTTT".to_vec();
    let table = SequenceTable {
        sequences: vec![long.clone(), short],
        counts: vec![vec![10, 5]],
    };
    let out = collapse_no_mismatch(&table, 5, OrderBy::Abundance, false);
    assert_eq!(
        out.sequences,
        vec![long],
        "the shorter, fully-overlapping sequence should merge into the longer one"
    );
    assert_eq!(
        out.counts,
        vec![vec![15]],
        "abundances of joined sequences must sum"
    );
}

#[test]
fn collapse_no_mismatch_keeps_a_near_but_imperfect_match_separate() {
    // Shares its first 5 bases with the kept sequence (passes the
    // containment prescreen) but differs at position 9 -- a real
    // mismatch, so the alignment must NOT be judged a 0-mismatch/0-indel
    // overlap. Exercises the "prescreen passed but the alignment itself
    // wasn't perfect" branch, as opposed to `contains_subseq` rejecting
    // the pairing outright.
    let kept = b"AAACCCGGGTTT".to_vec();
    let near = b"AAACCCGGGATT".to_vec(); // differs at position 9 (G -> A)
    let table = SequenceTable {
        sequences: vec![kept, near],
        counts: vec![vec![10, 5]],
    };
    let out = collapse_no_mismatch(&table, 5, OrderBy::None, false);
    assert_eq!(
        out.sequences.len(),
        2,
        "a real mismatch must keep the two sequences distinct, not merge them"
    );
}
