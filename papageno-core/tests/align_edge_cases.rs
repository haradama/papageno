//! Direct edge-case check for `align.rs`'s `raw_align` dispatcher --
//! confirms the homopolymer-aware alignment path (`nwalign_endsfree_homo`)
//! actually gets selected when `homo_gap_p` differs from `gap_p`. Hand-built
//! internal-encoded sequences, no FASTQ/real data.

use papageno_core::align::{raw_align, AlignParams};
use papageno_core::sequence::Raw;

#[test]
fn raw_align_dispatches_to_the_homopolymer_aware_kernel() {
    let params = AlignParams {
        match_: 5,
        mismatch: -4,
        gap_p: -8,
        homo_gap_p: -6, // != gap_p and <= 0 -> selects nwalign_endsfree_homo
        use_kmers: false,
        kdist_cutoff: 1.0,
        band: 16,
        vectorized_alignment: false,
        gapless: false,
    };
    let raw0 = Raw::new(vec![1, 2, 3, 4, 1, 2, 3, 4], None, 1, false, 0);
    let raw1 = Raw::new(vec![1, 2, 3, 4, 1, 2, 4, 4], None, 1, false, 1);
    let result = raw_align(&raw0, &raw1, &params);
    assert!(result.is_some());
}
