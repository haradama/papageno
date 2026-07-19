//! Validates the explicit-SSE2 `align::nwalign_vectorized2_simd` (Phase 7's
//! unsafe-SIMD experiment) against the already-validated scalar
//! `nwalign_vectorized2` (and this port's `nwalign_endsfree`), across many
//! lengths and band widths — the two must always agree exactly, since this
//! is meant to be a pure instruction-selection change (explicit SIMD instead
//! of hoping the compiler auto-vectorizes), not an algorithmic one.
//!
//! Extra emphasis on antidiagonal-width remainders 0..8: the SIMD fill step
//! processes full 8-lane chunks and falls back to scalar for the tail, so
//! every possible remainder needs direct coverage, not just whatever a
//! random length/band sweep happens to produce.

use papageno_core::align::{
    build_score, nwalign_endsfree, nwalign_vectorized2, nwalign_vectorized2_simd,
};
use papageno_core::sequence::int2nt;
mod common;
use common::RRng;

fn decode(aligned: &[u8]) -> String {
    String::from_utf8(int2nt(aligned)).unwrap()
}

fn random_seq(rng: &mut RRng, len: usize) -> Vec<u8> {
    (0..len)
        .map(|_| 1 + (rng.unif_rand() * 4.0) as u8)
        .collect()
}

/// Deliberately sweeps every antidiagonal-width remainder (mod 8) the SIMD
/// fill step's scalar tail can encounter, across a range of bands, rather
/// than relying on a random sweep to happen to hit each one.
///
/// Skips the `nwalign_endsfree` cross-check when either length is `<= 2`:
/// confirmed directly against the real, unmodified reference C++ (compiling
/// `nwalign_endsfree.cpp`/`nwalign_vectorized.cpp` verbatim) that the
/// reference's *own* `nwalign_endsfree` and `nwalign_vectorized2` genuinely
/// disagree on some very-short-sequence inputs (e.g. 1bp-vs-1bp, 2bp-vs-1bp)
/// at `band >= 1` — a real quirk in the reference itself, not a bug in
/// either port (this port faithfully reproduces both kernels' actual
/// behavior, quirk included). A broader real-reference sweep (lengths 1-10,
/// several band widths) found no disagreement once both sides are length 3
/// or more, so this is specific to degenerate near-empty inputs — of no
/// practical relevance (real ASVs are never under 100bp) — not a broader
/// small-length problem. The `simd == scalar` check right below is
/// unconditional at every length, since that (not agreement with a
/// different kernel) is what actually validates this file's new code.
#[test]
fn simd_matches_scalar_across_remainder_sizes() {
    let mut rng = RRng::new(20260718);
    let score = build_score(5, -4);

    for band in [0i32, 1, 2, 3, 4, 5, 6, 7, 8, 9, 15, 16, 17, 24, 25, 32, 50] {
        for len1 in 1usize..=80 {
            for &len_delta in &[0i64, 1, -1, 5, -5] {
                let len2 = (len1 as i64 + len_delta).max(1) as usize;
                let s1 = random_seq(&mut rng, len1);
                let s2 = random_seq(&mut rng, len2);

                let simd = nwalign_vectorized2_simd(&s1, &s2, 5, -4, -8, 0, band);
                let scalar = nwalign_vectorized2(&s1, &s2, 5, -4, -8, 0, band);

                assert_eq!(simd, scalar, "len1={len1} len2={len2} band={band}");

                if len1 <= 2 || len2 <= 2 {
                    continue; // known reference quirk on very short inputs, see this test's doc
                }
                let ef = nwalign_endsfree(&s1, &s2, &score, -8, band);
                assert_eq!(
                    (decode(&simd.0), decode(&simd.1)),
                    (decode(&ef.0), decode(&ef.1)),
                    "vs endsfree: len1={len1} len2={len2} band={band}"
                );
            }
        }
    }
}
