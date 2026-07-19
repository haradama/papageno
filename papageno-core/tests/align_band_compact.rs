//! Validates the band-compacted `align::nwalign_endsfree` (Phase 7): forces
//! a large randomized fuzz comparison against `nwalign_endsfree_full` — the
//! original, unmodified full-`(len1+1)×(len2+1)`-matrix implementation,
//! kept specifically for this purpose (see its doc comment) — across many
//! lengths and band widths. The two must always agree exactly: this is a
//! pure storage-layout change, not an algorithmic one (see
//! `nwalign_endsfree`'s doc for why).
//!
//! `tests/align_vectorized2_simd.rs`'s randomized sweep exercises
//! `nwalign_endsfree` indirectly (through the scalar/SIMD `nwalign_vectorized2`
//! equivalence), but this test is a direct, first-party check against the
//! exact prior implementation, including explicit length-1 and equal-length
//! edge cases those sweeps don't specifically target.

use papageno_core::align::{build_score, nwalign_endsfree, nwalign_endsfree_full};
mod common;
use common::RRng;

fn random_seq(rng: &mut RRng, len: usize) -> Vec<u8> {
    (0..len)
        .map(|_| 1 + (rng.unif_rand() * 4.0) as u8)
        .collect()
}

#[test]
fn nwalign_endsfree_band_compact_matches_full_matrix() {
    let score = build_score(5, -4);
    let mut rng = RRng::new(20260717);
    let bands = [0i32, 1, 2, 5, 15, 16, 17, 50, 1000];

    for trial in 0..4000 {
        let len1 = 1 + (rng.unif_rand() * 400.0) as usize;
        let len2 = 1 + (rng.unif_rand() * 400.0) as usize;
        let band = bands[trial % bands.len()];
        let s1 = random_seq(&mut rng, len1);
        let s2 = random_seq(&mut rng, len2);

        let compact = nwalign_endsfree(&s1, &s2, &score, -8, band);
        let full = nwalign_endsfree_full(&s1, &s2, &score, -8, band);

        assert_eq!(
            compact, full,
            "trial {trial}: len1={len1} len2={len2} band={band}"
        );
    }

    // Explicit equal-length edge cases (len1==len2 takes a different `bands()`
    // branch than len1<len2/len1>len2).
    for &(len1, len2) in &[(1usize, 1usize), (50, 50), (250, 250)] {
        for &band in &bands {
            let s1 = random_seq(&mut rng, len1);
            let s2 = random_seq(&mut rng, len2);
            let compact = nwalign_endsfree(&s1, &s2, &score, -8, band);
            let full = nwalign_endsfree_full(&s1, &s2, &score, -8, band);
            assert_eq!(compact, full, "equal-length case: len={len1} band={band}");
        }
    }
}
