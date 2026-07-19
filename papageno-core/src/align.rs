//! Banded Needleman–Wunsch alignment, matching dada2's `nwalign_endsfree.cpp`
//! (row-major kernels) and `nwalign_vectorized.cpp` ([`nwalign_vectorized2`],
//! the anti-diagonal kernel dada2's real `VECTORIZED_ALIGNMENT=TRUE` default
//! actually executes).
//!
//! Sequences are internal-encoded (`A=1..T=4`). Each function returns the two
//! aligned sequences as internal-encoded byte vectors, with gaps as [`GAP`]
//! (ASCII `-`). Tie-breaking follows the reference exactly (up ≥ diag wins, then
//! left ≥ diag), which is load-bearing: the clustering result depends on it.

use crate::sequence::{kmer_dist, kord_dist, Raw, GAP, KMER_SIZE};
use std::cell::RefCell;

thread_local! {
    static SCRATCH: RefCell<(Vec<i32>, Vec<i32>)> = const { RefCell::new((Vec::new(), Vec::new())) };
    static VEC_SCRATCH: RefCell<(Vec<i16>, Vec<i16>, Vec<i16>)> =
        const { RefCell::new((Vec::new(), Vec::new(), Vec::new())) };
    static SCORE_CACHE: RefCell<Option<(i32, i32, Score)>> = const { RefCell::new(None) };
}

/// Borrow the thread-local scratch `d` (score) / `p` (traceback-pointer)
/// matrices, growing them to at least `n` cells if needed, and reused
/// across calls rather than freshly allocated every time.
///
/// This is safe to reuse without clearing because every cell either (a) gets
/// explicitly written before being read within a single call — row 0,
/// column 0, the `-9999` band-boundary sentinels, and every in-band cell are
/// all written by the DP fill loop before any subsequent read touches them,
/// a standard banded-DP property — or (b) is never read at all. Leftover
/// content from a previous, differently-shaped call is therefore never
/// observed. This matters because profiling showed the naive
/// `vec![0i32; (len1+1)*(len2+1)]` allocate-and-zero (of what's mostly an
/// *unused* matrix — the band only covers a thin diagonal strip) dominating
/// over the DP fill loop it was allocated for.
fn with_scratch<R>(n: usize, f: impl FnOnce(&mut [i32], &mut [i32]) -> R) -> R {
    SCRATCH.with(|s| {
        let mut s = s.borrow_mut();
        let (d, p) = &mut *s;
        if d.len() < n {
            d.resize(n, 0);
            p.resize(n, 0);
        }
        f(&mut d[..n], &mut p[..n])
    })
}

/// 4×4 nucleotide score matrix, indexed by `nt-1` (`A=0..T=3`).
pub type Score = [[i32; 4]; 4];

/// Build a score matrix from a match/mismatch pair (`raw_align`, `nwalign_endsfree.cpp:44`).
pub fn build_score(match_: i32, mismatch: i32) -> Score {
    let mut s = [[0i32; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            s[i][j] = if i == j { match_ } else { mismatch };
        }
    }
    s
}

/// Cached [`build_score`] for hot call sites where `match_`/`mismatch` are
/// constant across many calls — `raw_align` (`sub.rs`) calls this once per
/// raw compared during clustering, but a single run always uses one fixed
/// `AlignParams`, so `match_`/`mismatch` never actually change between
/// calls on a given thread. Recomputes only when they do (in practice:
/// once, on a thread's first call, matching the reference's own scoring
/// matrix being built once up front rather than per comparison).
pub fn build_score_cached(match_: i32, mismatch: i32) -> Score {
    SCORE_CACHE.with(|c| {
        let mut c = c.borrow_mut();
        if let Some((m, mm, score)) = *c {
            if m == match_ && mm == mismatch {
                return score;
            }
        }
        let score = build_score(match_, mismatch);
        *c = Some((match_, mismatch, score));
        score
    })
}

#[cfg(test)]
mod internal_tests {
    use super::*;

    #[test]
    fn build_score_cached_reuses_the_thread_local_cache_on_a_repeat_call() {
        let first = build_score_cached(7, -3);
        let second = build_score_cached(7, -3); // same (match_, mismatch) -> cache hit
        assert_eq!(first, second);
    }

    #[test]
    #[should_panic(expected = "N-W Align out of range")]
    fn traceback_panics_on_a_corrupt_pointer_matrix() {
        // A `p` matrix with a value that's none of the three legal
        // traceback codes (1=diag, 2=left, 3=up) -- a genuine DP-fill
        // invariant violation this function defends against, never
        // produced by a correct fill (this port's DP fill is validated
        // against real R elsewhere), but real, general-purpose logic
        // worth confirming directly on this private helper.
        let s1 = [1u8];
        let s2 = [1u8];
        let ncol = 2usize; // ncol = len2+1
        let idx = |i: i64, j: i64| -> usize { (i * ncol as i64 + j) as usize };
        let mut p = vec![0i32; 4];
        p[idx(1, 1)] = 99; // invalid pointer code
        traceback(&p, &s1, &s2, idx);
    }
}

/// The `-9999` band-boundary sentinel used by the reference DP.
const NEG: i32 = -9999;

#[inline]
fn diag_score(score: &Score, a: u8, b: u8) -> i32 {
    score[(a - 1) as usize][(b - 1) as usize]
}

/// Compute the left/right band widths given the two sequence lengths.
fn bands(len1: i64, len2: i64, band: i64) -> (i64, i64) {
    if len2 > len1 {
        (band, band + len2 - len1)
    } else if len1 > len2 {
        (band + len1 - len2, band)
    } else {
        (band, band)
    }
}

/// Fill the `-9999` band boundaries into `d` (shared by every banded variant).
/// `idx` maps an (absolute row, absolute column) pair to `d`'s flat storage —
/// a plain `|i, j| (i*ncol+j) as usize` for the full-width layout, or a
/// band-compacted mapping (see [`nwalign_endsfree`]'s doc) — the boundary
/// *positions* (columns `i-lband-1` and `i+rband+1`) are the same either way.
fn fill_band_boundaries(
    d: &mut [i32],
    len1: i64,
    len2: i64,
    band: i64,
    lband: i64,
    rband: i64,
    idx: impl Fn(i64, i64) -> usize,
) {
    if band >= 0 && (band < len1 || band < len2) {
        for i in 0..=len1 {
            if i - lband - 1 >= 0 {
                d[idx(i, i - lband - 1)] = NEG;
            }
            if i + rband + 1 <= len2 {
                d[idx(i, i + rband + 1)] = NEG;
            }
        }
    }
}

/// Traceback over the `p` matrix, producing the (reversed-then-corrected)
/// aligned pair. `idx` is the same row/column-to-flat-storage mapping
/// [`fill_band_boundaries`] takes.
fn traceback(
    p: &[i32],
    s1: &[u8],
    s2: &[u8],
    idx: impl Fn(i64, i64) -> usize,
) -> (Vec<u8>, Vec<u8>) {
    let mut al0: Vec<u8> = Vec::new();
    let mut al1: Vec<u8> = Vec::new();
    let mut i = s1.len() as i64;
    let mut j = s2.len() as i64;
    while i > 0 || j > 0 {
        match p[idx(i, j)] {
            1 => {
                i -= 1;
                j -= 1;
                al0.push(s1[i as usize]);
                al1.push(s2[j as usize]);
            }
            2 => {
                j -= 1;
                al0.push(GAP);
                al1.push(s2[j as usize]);
            }
            3 => {
                i -= 1;
                al0.push(s1[i as usize]);
                al1.push(GAP);
            }
            _ => panic!("N-W Align out of range."),
        }
    }
    al0.reverse();
    al1.reverse();
    (al0, al1)
}

/// Banded ends-free Needleman–Wunsch (`nwalign_endsfree`, `nwalign_endsfree.cpp:76`).
/// Terminal gaps are free (rows/cols seeded to 0; final row/col gaps unpenalized).
///
/// For `band >= 0` (dada2's only real usage — `BAND_SIZE=16` in production;
/// `band < 0` is only ever passed by `mergePairs`' overlap alignment and
/// `collapseNoMismatch`'s dedup check, both far off the clustering hot path)
/// this stores the DP matrices **band-compacted**: each row only allocates
/// `lband+rband+3` cells (the band width plus two boundary-sentinel slots)
/// instead of the full `len2+1` columns. A cell's *absolute* row/column
/// `(i, j)` maps to flat storage via `idx(i, j) = i*w + (j - i + lband + 1)`
/// — the `- i` term is what makes this compaction work: it re-centers each
/// row's *local* column coordinate on the band's own diagonal, so the
/// band's `lband+rband+3` active columns land in the *same* small range of
/// local indices for every row, however large `len2` actually is. Profiling
/// showed the earlier
/// full-`(len1+1)×(len2+1)`-matrix allocation wasting most of its memory
/// traffic on cells the band never touches — for a ~250bp read with the
/// real `band=16`, the band covers roughly 1/7th of what was allocated.
///
/// This is a pure storage-layout change: every read/write, loop bound, and
/// tie-break in the DP recurrence below is copied verbatim from the
/// original full-width version (still kept, as [`nwalign_endsfree_full`],
/// for the `band < 0` case) with `at(i, j)` replaced by `idx(i, j)` — same
/// algorithm, different flat-array mapping. Validated against the real dada2
/// reference implementation — both its curated alignment corpus and a large
/// randomized fuzz corpus that exercises `nwalign_endsfree` directly — plus a
/// byte-identical CLI-output diff on the stress dataset.
pub fn nwalign_endsfree(
    s1: &[u8],
    s2: &[u8],
    score: &Score,
    gap_p: i32,
    band: i32,
) -> (Vec<u8>, Vec<u8>) {
    if band < 0 {
        return nwalign_endsfree_full(s1, s2, score, gap_p, band);
    }

    let len1 = s1.len() as i64;
    let len2 = s2.len() as i64;
    let band = band as i64;
    let (lband, rband) = bands(len1, len2, band);
    let w = lband + rband + 3;
    let n = ((len1 + 1) * w) as usize;

    with_scratch(n, |d, p| {
        let idx = |i: i64, j: i64| -> usize { (i * w + (j - i + lband + 1)) as usize };

        // Row 0 / column 0 seed cells, restricted to the (small) local-index
        // range the compacted layout actually has room for — exactly the
        // cells the band-compacted `idx` can address, which is also exactly
        // the set the DP recurrence below ever reads (see this function's
        // doc: unreachable cells here were never legitimately read even in
        // the full-width layout).
        for i in 0..=len1.min(lband + 1) {
            d[idx(i, 0)] = 0;
            p[idx(i, 0)] = 3;
        }
        for j in 0..=len2.min(rband + 1) {
            d[idx(0, j)] = 0;
            p[idx(0, j)] = 2;
        }

        fill_band_boundaries(d, len1, len2, band, lband, rband, idx);

        for i in 1..=len1 {
            let (l, r) = row_bounds(i, len1, len2, band, lband, rband);
            for j in l..=r {
                let left = if i == len1 {
                    d[idx(i, j - 1)]
                } else {
                    d[idx(i, j - 1)] + gap_p
                };
                let up = if j == len2 {
                    d[idx(i - 1, j)]
                } else {
                    d[idx(i - 1, j)] + gap_p
                };
                let diag = d[idx(i - 1, j - 1)]
                    + diag_score(score, s1[(i - 1) as usize], s2[(j - 1) as usize]);
                fill_cell(d, p, idx(i, j), up, left, diag);
            }
        }
        traceback(p, s1, s2, idx)
    })
}

/// The original full-`(len1+1)×(len2+1)`-matrix [`nwalign_endsfree`], kept
/// for `band < 0` (unbanded) callers — band compaction has nothing to
/// compact to when there's no band, so this is simpler and no slower for
/// that case. See [`nwalign_endsfree`]'s doc for why splitting on `band`'s
/// sign is safe: identical algorithm either way, only the flat-storage
/// mapping differs. `pub` (rather than private) specifically so
/// `tests/align_band_compact.rs` can call it directly and diff its output
/// against the now-compacted `nwalign_endsfree` on banded (`band >= 0`)
/// inputs — the two must always agree there too, even though this function
/// itself is normally only reached internally for `band < 0`.
pub fn nwalign_endsfree_full(
    s1: &[u8],
    s2: &[u8],
    score: &Score,
    gap_p: i32,
    band: i32,
) -> (Vec<u8>, Vec<u8>) {
    let len1 = s1.len() as i64;
    let len2 = s2.len() as i64;
    let ncol = len2 + 1;
    let n = ((len1 + 1) * ncol) as usize;
    with_scratch(n, |d, p| {
        let at = |i: i64, j: i64| (i * ncol + j) as usize;

        for i in 0..=len1 {
            d[at(i, 0)] = 0;
            p[at(i, 0)] = 3;
        }
        for j in 0..=len2 {
            d[at(0, j)] = 0;
            p[at(0, j)] = 2;
        }

        let (lband, rband) = bands(len1, len2, band as i64);
        fill_band_boundaries(d, len1, len2, band as i64, lband, rband, at);

        for i in 1..=len1 {
            let (l, r) = row_bounds(i, len1, len2, band as i64, lband, rband);
            for j in l..=r {
                let left = if i == len1 {
                    d[at(i, j - 1)]
                } else {
                    d[at(i, j - 1)] + gap_p
                };
                let up = if j == len2 {
                    d[at(i - 1, j)]
                } else {
                    d[at(i - 1, j)] + gap_p
                };
                let diag = d[at(i - 1, j - 1)]
                    + diag_score(score, s1[(i - 1) as usize], s2[(j - 1) as usize]);
                fill_cell(d, p, at(i, j), up, left, diag);
            }
        }
        traceback(p, s1, s2, at)
    })
}

/// Banded ends-free NW with a separate homopolymer gap penalty
/// (`nwalign_endsfree_homo`, `nwalign_endsfree.cpp:220`).
pub fn nwalign_endsfree_homo(
    s1: &[u8],
    s2: &[u8],
    score: &Score,
    gap_p: i32,
    homo_gap_p: i32,
    band: i32,
) -> (Vec<u8>, Vec<u8>) {
    let len1 = s1.len() as i64;
    let len2 = s2.len() as i64;
    let ncol = len2 + 1;
    let homo1 = homopolymer_mask(s1);
    let homo2 = homopolymer_mask(s2);

    let n = ((len1 + 1) * ncol) as usize;
    with_scratch(n, |d, p| {
        let at = |i: i64, j: i64| (i * ncol + j) as usize;

        for i in 0..=len1 {
            d[at(i, 0)] = 0;
            p[at(i, 0)] = 3;
        }
        for j in 0..=len2 {
            d[at(0, j)] = 0;
            p[at(0, j)] = 2;
        }

        let (lband, rband) = bands(len1, len2, band as i64);
        fill_band_boundaries(d, len1, len2, band as i64, lband, rband, at);

        for i in 1..=len1 {
            let (l, r) = row_bounds(i, len1, len2, band as i64, lband, rband);
            for j in l..=r {
                let left = if i == len1 {
                    d[at(i, j - 1)]
                } else if homo2[(j - 1) as usize] {
                    d[at(i, j - 1)] + homo_gap_p
                } else {
                    d[at(i, j - 1)] + gap_p
                };
                let up = if j == len2 {
                    d[at(i - 1, j)]
                } else if homo1[(i - 1) as usize] {
                    d[at(i - 1, j)] + homo_gap_p
                } else {
                    d[at(i - 1, j)] + gap_p
                };
                let diag = d[at(i - 1, j - 1)]
                    + diag_score(score, s1[(i - 1) as usize], s2[(j - 1) as usize]);
                fill_cell(d, p, at(i, j), up, left, diag);
            }
        }
        traceback(p, s1, s2, at)
    })
}

/// Global (non-ends-free) banded NW (`nwalign`, `nwalign_endsfree.cpp:403`).
/// Used only by the R-facing `C_nwalign`; not part of the dada core.
pub fn nwalign(s1: &[u8], s2: &[u8], score: &Score, gap_p: i32, band: i32) -> (Vec<u8>, Vec<u8>) {
    let len1 = s1.len() as i64;
    let len2 = s2.len() as i64;
    let ncol = len2 + 1;
    let mut d = vec![0i32; ((len1 + 1) * ncol) as usize];
    let mut p = vec![0i32; ((len1 + 1) * ncol) as usize];
    let at = |i: i64, j: i64| (i * ncol + j) as usize;

    d[at(0, 0)] = 0;
    p[at(0, 0)] = 0; // never queried
    for i in 1..=len1 {
        d[at(i, 0)] = d[at(i - 1, 0)] + gap_p;
        p[at(i, 0)] = 3;
    }
    for j in 1..=len2 {
        d[at(0, j)] = d[at(0, j - 1)] + gap_p;
        p[at(0, j)] = 2;
    }

    let (lband, rband) = bands(len1, len2, band as i64);
    fill_band_boundaries(&mut d, len1, len2, band as i64, lband, rband, at);

    for i in 1..=len1 {
        let (l, r) = row_bounds(i, len1, len2, band as i64, lband, rband);
        for j in l..=r {
            let left = d[at(i, j - 1)] + gap_p;
            let up = d[at(i - 1, j)] + gap_p;
            let diag =
                d[at(i - 1, j - 1)] + diag_score(score, s1[(i - 1) as usize], s2[(j - 1) as usize]);
            fill_cell(&mut d, &mut p, at(i, j), up, left, diag);
        }
    }
    traceback(&p, s1, s2, at)
}

/// No-gap "alignment": pad the shorter sequence with trailing gaps
/// (`nwalign_gapless`, `nwalign_endsfree.cpp:539`).
pub fn nwalign_gapless(s1: &[u8], s2: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let len = s1.len().max(s2.len());
    let mut al0 = Vec::with_capacity(len);
    let mut al1 = Vec::with_capacity(len);
    for i in 0..len {
        al0.push(if i < s1.len() { s1[i] } else { GAP });
        al1.push(if i < s2.len() { s2[i] } else { GAP });
    }
    (al0, al1)
}

/// Per-row DP column bounds under banding (`nwalign_endsfree.cpp:123`).
#[inline]
fn row_bounds(i: i64, _len1: i64, len2: i64, band: i64, lband: i64, rband: i64) -> (i64, i64) {
    if band >= 0 {
        let mut l = i - lband;
        if l < 1 {
            l = 1;
        }
        let mut r = i + rband;
        if r > len2 {
            r = len2;
        }
        (l, r)
    } else {
        (1, len2)
    }
}

/// Fill one DP cell with the reference tie-break: up ≥ diag & up ≥ left -> up(3);
/// else left ≥ diag -> left(2); else diag(1) (`nwalign_endsfree.cpp:147`).
#[inline]
fn fill_cell(d: &mut [i32], p: &mut [i32], cell: usize, up: i32, left: i32, diag: i32) {
    if up >= diag && up >= left {
        d[cell] = up;
        p[cell] = 3;
    } else if left >= diag {
        d[cell] = left;
        p[cell] = 2;
    } else {
        d[cell] = diag;
        p[cell] = 1;
    }
}

/// Mark positions that lie inside a homopolymer run of length ≥ 3
/// (`nwalign_endsfree_homo`, `nwalign_endsfree.cpp:230`).
fn homopolymer_mask(s: &[u8]) -> Vec<bool> {
    let len = s.len();
    let mut homo = vec![false; len];
    let mut i = 0usize;
    for j in 0..len {
        if j == len - 1 || s[j] != s[j + 1] {
            let run_ge3 = j - i >= 2; // run length = j-i+1 >= 3
            for k in i..=j {
                homo[k] = run_ge3;
            }
            i = j + 1;
        }
    }
    homo
}

/// Anti-diagonal banded ends-free Needleman–Wunsch — dada2's actual
/// real-world default kernel (`nwalign_vectorized2`, `nwalign_vectorized.cpp:71`).
/// `VECTORIZED_ALIGNMENT=TRUE` is dada.R's real default, so *this* is the
/// kernel real dada2 usage actually executes, not [`nwalign_endsfree`].
///
/// **Not wired into `sub.rs`'s `raw_align` by default**, despite being the
/// reference's real default — measured ~25% *slower* than the
/// [`nwalign_endsfree`] stand-in on a realistic 40,500-read-pair stress
/// dataset (byte-identical output; genuinely slower, not just "different").
/// The reference doesn't reach for explicit SIMD intrinsics here (unlike its
/// `kmer_dist_SSEi`); instead it reorganizes the DP matrix onto
/// *anti-diagonals* — cells that share no dependency on each other, only on
/// the previous one or two diagonals — which lets a compiler auto-vectorize
/// the per-diagonal inner loop. That auto-vectorization is *why* the
/// reference is fast; nothing here confirms rustc/LLVM does the same for
/// this Rust translation, and the extra anti-diagonal bookkeeping (phase
/// transitions, a separate diagonal-score pass, ends-free boundary
/// recalculation every row) is real, non-vectorized overhead the row-major
/// kernel doesn't pay. Kept here — fully ported, tested, and documented,
/// just not the active default — as a correctness-validated foundation for a
/// future explicit-SIMD-intrinsics attempt, which is what closing this speed
/// gap for real would require. See `sub.rs`'s `raw_align` doc for the full
/// story.
///
/// Ported index-by-index from the reference, not "understood and
/// reimplemented" — this indexing scheme (a `(row, col)` coordinate system
/// where `row = i+j` is the anti-diagonal number and `col` walks along it,
/// plus three separate seq1-driven/seq2-driven phase transitions per row:
/// upper-triangle / banded / lower-triangle) is easy to get subtly wrong.
/// Empirically confirmed against the real dada2 reference (a randomized fuzz
/// corpus of 3000 reference cases spanning lengths 1-400bp and 9 band widths)
/// that the reference's own `nwalign_vectorized2` and `nwalign_endsfree`
/// agree exactly on every one of those cases — i.e. this function's result
/// must equal [`nwalign_endsfree`]'s on any real (non-degenerate) input; a
/// mismatch on such an input is this function's bug, not a legitimate
/// algorithmic difference.
///
/// **Caveat found later** (`nwalign_vectorized2_simd`'s validation, which
/// swept far shorter lengths than this corpus does): the real reference's
/// own two kernels can genuinely disagree on degenerate very-short inputs
/// (either sequence `<= 2`bp, `band >= 1`) — confirmed directly against the
/// compiled, unmodified reference C++. Of no practical relevance (real ASVs
/// are never under 100bp) but a real exception to "always agree" as stated
/// above, which was accurate for the corpus tested, not literally universal.
pub fn nwalign_vectorized2(
    s1_in: &[u8],
    s2_in: &[u8],
    match_in: i32,
    mismatch_in: i32,
    gap_p_in: i32,
    end_gap_p_in: i32,
    band_in: i32,
) -> (Vec<u8>, Vec<u8>) {
    let match_ = match_in as i64;
    let mismatch = mismatch_in as i64;
    let gap_p = gap_p_in as i64;
    let end_gap_p = end_gap_p_in as i64;

    // Ensure s1 is the shorter sequence internally; restore input order on return.
    let swap = s1_in.len() > s2_in.len();
    let (s1, s2): (&[u8], &[u8]) = if swap { (s2_in, s1_in) } else { (s1_in, s2_in) };
    let len1 = s1.len() as i64;
    let len2 = s2.len() as i64;

    let band: i64 = if band_in < 0 { len2 } else { band_in as i64 };

    let start_col: i64 = 1 + (1 + band.min(len1)) / 2;
    // 2 = left boundary + right boundary sentinel columns (the `fill_val` guards below).
    let ncol: i64 = 2 + start_col + (len2 - len1 + band).min(len2) / 2;
    let nrow: i64 = len1 + len2 + 1;
    let n_dp = (ncol * nrow) as usize;

    // `i16`, matching the reference's own data type exactly (`int16_t`) —
    // half the width of this module's other kernels' `i32`, so twice as many
    // lanes fit in a SIMD register; realistic dada2 inputs (ASV-scale
    // lengths, small match/mismatch/gap constants) never approach the i16
    // range boundary. Reused across calls via a thread-local scratch buffer
    // rather than freshly allocated+zeroed every time, for the same reason
    // and with the same safety argument as this module's `with_scratch` for
    // the row-major kernel: every cell is written before being read within a
    // call (row 0, boundary sentinels, and every anti-diagonal cell, via the
    // same reasoning as the row-major kernel) or never read at all.
    let (mut d, mut p, mut diag_buf) = VEC_SCRATCH.with(|s| {
        let mut s = s.borrow_mut();
        if s.0.len() < n_dp {
            s.0.resize(n_dp, 0);
            s.1.resize(n_dp, 0);
        }
        if s.2.len() < ncol as usize {
            s.2.resize(ncol as usize, 0);
        }
        (
            std::mem::take(&mut s.0),
            std::mem::take(&mut s.1),
            std::mem::take(&mut s.2),
        )
    });
    let at = |row: i64, col: i64| -> usize { (row * ncol + col) as usize };

    // A sentinel guaranteed to lose every DP comparison, marking cells outside
    // the band (mirrors this module's `NEG` sentinel for the row-major kernel).
    let fill_val: i16 = (i16::MIN as i64 / 2 - mismatch.min(gap_p).min(match_.min(0))) as i16;
    for row in 0..nrow {
        d[at(row, 0)] = fill_val;
        d[at(row, 1)] = fill_val;
        d[at(row, ncol - 2)] = fill_val;
        d[at(row, ncol - 1)] = fill_val;
    }

    // Starting point (i=0, j=0).
    d[at(0, start_col)] = 0;
    p[at(0, start_col)] = 0; // never queried

    // Left "column": ends-free gap down the left edge (i=1.., j=0).
    {
        let mut row = 1i64;
        let mut col = start_col - 1;
        let mut d_free = end_gap_p;
        while row < 1 + band.min(len1) {
            d[at(row, col)] = d_free as i16;
            p[at(row, col)] = 3;
            if row % 2 == 0 {
                col -= 1;
            }
            row += 1;
            d_free += end_gap_p;
        }
    }

    // Top "row": ends-free gap across the top edge (i=0, j=1..).
    {
        let mut row = 1i64;
        let mut col = start_col;
        let mut d_free = end_gap_p;
        while row < 1 + (band + len2 - len1).min(len2) {
            d[at(row, col)] = d_free as i16;
            p[at(row, col)] = 2;
            if row % 2 == 1 {
                col += 1;
            }
            row += 1;
            d_free += end_gap_p;
        }
    }

    // Main DP sweep over anti-diagonals row=2..=len1+len2 (rows 0/1 are the
    // ends-free seeds above). `col_min`/`col_max` are this row's active column
    // range; `i_max`/`j_min` are the (i,j) values at `col_min` (the leftmost
    // active column — i is largest there, j smallest, since i decreases/j
    // increases moving right along a diagonal).
    let mut row = 2i64;
    let mut col_min = start_col;
    let mut col_max = start_col;
    let mut i_max = 0i64;
    let mut j_min = 0i64;
    let mut even = true;
    let mut recalc_left = false;
    let mut recalc_right = false;

    while row <= len1 + len2 {
        // Snapshot this row's fill range/parity *before* any boundary-phase
        // adjustment below mutates `col_min`/`col_max` — the ends-free
        // recalculation further down deliberately reads from this row's
        // *original* left/up neighbor base, not the post-adjustment one
        // (mirrors the reference's `ptr_left`/`ptr_up`, which are computed
        // once per row and never reassigned until the next iteration).
        let fill_col_min = col_min;
        let fill_col_max = col_max;
        let even_off: i64 = if even { 1 } else { 0 };

        // Diagonal-move source: from (i-1,j-1), i.e. row-2, same col.
        {
            let mut i = i_max;
            let mut j = j_min;
            let mut col = fill_col_min;
            while col <= fill_col_max {
                let sc = if s1[i as usize] == s2[j as usize] {
                    match_
                } else {
                    mismatch
                };
                diag_buf[col as usize] = (d[at(row - 2, col)] as i64 + sc) as i16;
                col += 1;
                i -= 1;
                j += 1;
            }
        }

        // Fill this anti-diagonal (`dploop_vec`/`dploop_vec_swap`,
        // `nwalign_vectorized.cpp:7`/`:33`). Tie-break is up≥left≥diag when
        // `!swap`, left≥up≥diag when `swap` — mathematically the same
        // "up≥diag && up≥left -> up; else left≥diag -> left; else diag" policy
        // as the row-major kernel's `fill_cell` (verified equivalent by hand
        // across every up/left/diag tie combination), just derived via a
        // max-then-compare-to-diag formulation instead of a direct
        // three-way comparison.
        {
            let mut col = fill_col_min;
            while col <= fill_col_max {
                let left = d[at(row - 1, col - even_off)] as i64 + gap_p;
                let up = d[at(row - 1, col + 1 - even_off)] as i64 + gap_p;
                let diag = diag_buf[col as usize] as i64;
                let (entry, pentry) = if swap {
                    let (e0, pe0) = if left >= up { (left, 2) } else { (up, 3) };
                    if e0 >= diag {
                        (e0, pe0)
                    } else {
                        (diag, 1)
                    }
                } else {
                    let (e0, pe0) = if up >= left { (up, 3) } else { (left, 2) };
                    if e0 >= diag {
                        (e0, pe0)
                    } else {
                        (diag, 1)
                    }
                };
                d[at(row, col)] = entry as i16;
                p[at(row, col)] = pentry;
                col += 1;
            }
        }

        // Offset to the boundary once the top wedge (prefilled above) is done.
        if row == band.min(len1) {
            col_min -= 1;
            i_max += 1;
            j_min -= 1;
        }
        if row == (band + len2 - len1).min(len2) {
            col_max += 1;
        }

        // Recalculate ends-free cells for the lower boundary. `end_gap_p >
        // gap_p` always holds for the real ends-free case (`end_gap_p=0`,
        // dada2's actual usage) — not a rarely-taken branch in practice.
        if end_gap_p > gap_p {
            // Left column.
            if recalc_left {
                let d_free = d[at(row - 1, fill_col_min - even_off)] as i64 + end_gap_p;
                let cur = d[at(row, col_min)] as i64;
                if d_free > cur {
                    d[at(row, col_min)] = d_free as i16;
                    p[at(row, col_min)] = 2;
                } else if !swap && d_free == cur && p[at(row, col_min)] == 1 {
                    // left gap takes precedence over diagonal move (for consistency)
                    p[at(row, col_min)] = 2;
                } else if swap && d_free == cur && p[at(row, col_min)] != 2 {
                    // left-is-up, and takes precedence over other moves
                    p[at(row, col_min)] = 2;
                }
            }
            if i_max == len1 - 1 {
                recalc_left = true;
            }
            // Right column.
            if recalc_right {
                let up_col = fill_col_min + 1 - even_off + (col_max - col_min);
                let d_free = d[at(row - 1, up_col)] as i64 + end_gap_p;
                let cur = d[at(row, col_max)] as i64;
                if d_free > cur {
                    d[at(row, col_max)] = d_free as i16;
                    p[at(row, col_max)] = 3;
                } else if !swap && d_free == cur && p[at(row, col_max)] != 3 {
                    // up gap takes precedence over left or diagonal move (for consistency)
                    p[at(row, col_max)] = 3;
                } else if swap && d_free == cur && p[at(row, col_max)] == 1 {
                    // up-is-left, and takes precedence over diagonal
                    p[at(row, col_max)] = 3;
                }
            }
            if (row + 1) / 2 + col_max - start_col == len2 {
                recalc_right = true;
            }
        }

        // Update indices for the next row — left edge (seq1-driven phase).
        if row < band && row < len1 {
            // upper triangle for seq1
            if even {
                col_min -= 1;
            }
            i_max += 1;
        } else if i_max < len1 - 1 {
            // banded area
            if band % 2 == 0 {
                if even {
                    j_min += 1;
                } else {
                    i_max += 1;
                }
            } else {
                // odd band
                if even {
                    col_min -= 1;
                    i_max += 1;
                } else {
                    col_min += 1;
                    j_min += 1;
                }
            }
        } else {
            // lower triangle for seq1
            if !even {
                col_min += 1;
            }
            j_min += 1;
        }

        // Update indices for the next row — right edge (seq2-driven phase).
        if row < (band + len2 - len1).min(len2) {
            if !even {
                col_max += 1;
            }
        } else if (row + 1) / 2 + col_max - start_col < len2 {
            if (band + len2 - len1) % 2 == 0 {
                if even {
                    col_max -= 1;
                } else {
                    col_max += 1;
                }
            }
            // odd combined band: no action
        } else if even {
            col_max -= 1;
        }

        row += 1;
        even = !even;
    }

    // Traceback: cell (i,j) lives at physical (row=i+j, col=(2*start_col+j-i)/2).
    let mut al0: Vec<u8> = Vec::new();
    let mut al1: Vec<u8> = Vec::new();
    let mut i = len1;
    let mut j = len2;
    while i > 0 || j > 0 {
        let col = (2 * start_col + j - i) / 2;
        match p[at(i + j, col)] {
            1 => {
                i -= 1;
                j -= 1;
                al0.push(s1[i as usize]);
                al1.push(s2[j as usize]);
            }
            2 => {
                j -= 1;
                al0.push(GAP);
                al1.push(s2[j as usize]);
            }
            3 => {
                i -= 1;
                al0.push(s1[i as usize]);
                al1.push(GAP);
            }
            _ => panic!("N-W Align out of range."),
        }
    }
    al0.reverse();
    al1.reverse();

    // Return the scratch buffers to the thread-local pool for the next call.
    VEC_SCRATCH.with(|s| {
        let mut s = s.borrow_mut();
        s.0 = d;
        s.1 = p;
        s.2 = diag_buf;
    });

    // al0 is aligned to the (possibly internally-swapped) `s1`; restore the
    // caller's original (s1_in, s2_in) order.
    if swap {
        (al1, al0)
    } else {
        (al0, al1)
    }
}

/// Explicit SSE2 kernel for [`nwalign_vectorized2_simd`]'s per-anti-diagonal
/// fill step: computes 8 `i16` lanes (columns) per call, replicating
/// [`nwalign_vectorized2`]'s scalar `entry`/`pentry` derivation exactly
/// (`e0 = max(up,left)` with the swap-dependent tie-break code, then
/// `entry = max(e0,diag)` with `diag` winning ties against `e0` reversed —
/// see that function's fill-step comment). SSE2 is part of the x86-64
/// baseline ABI (unconditionally available, no runtime feature detection
/// needed), unlike e.g. AVX2.
///
/// Uses `_mm_max_epi16` for both the `up`-vs-`left` and `e0`-vs-`diag`
/// picks (max is correct for the *value* in both cases regardless of the
/// swap flag, since it's commutative) and manual AND/ANDNOT/OR blends for
/// the *pointer-code* picks, since SSE2 (unlike SSE4.1) has no variable
/// blend instruction.
///
/// # Safety
/// `left_base`, `up_base`, `diag_base` must each be valid to read, and
/// `d_out_base`/`p_out_base` valid to write, `n_simd + 7` contiguous `i16`s
/// from their respective base (the last load/store starts at offset
/// `n_simd - 8` and touches 8 elements). The caller derives all five
/// pointers using the exact same `at(row, col)` index arithmetic the
/// already-validated scalar fill step uses, over the exact same `col`
/// range (`fill_col_min..fill_col_min+n_simd`, a sub-range of
/// `fill_col_min..=fill_col_max`) — so every position this function
/// touches is one the scalar step already reads/writes safely for the same
/// inputs; this function only changes the access *width* (8 at a time),
/// never the index range itself.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "sse2")]
unsafe fn fill_diagonal_sse2(
    left_base: *const i16,
    up_base: *const i16,
    diag_base: *const i16,
    d_out_base: *mut i16,
    p_out_base: *mut i16,
    n_simd: usize,
    gap_p: i16,
    swap: bool,
) {
    use std::arch::x86_64::*;

    let gap_vec = _mm_set1_epi16(gap_p);
    let two_vec = _mm_set1_epi16(2);
    let three_vec = _mm_set1_epi16(3);
    let one_vec = _mm_set1_epi16(1);

    let mut i = 0usize;
    while i < n_simd {
        let left_raw = unsafe { _mm_loadu_si128(left_base.add(i) as *const __m128i) };
        let up_raw = unsafe { _mm_loadu_si128(up_base.add(i) as *const __m128i) };
        let diag = unsafe { _mm_loadu_si128(diag_base.add(i) as *const __m128i) };

        let left = _mm_add_epi16(left_raw, gap_vec);
        let up = _mm_add_epi16(up_raw, gap_vec);

        let e0 = _mm_max_epi16(up, left);
        let pe0 = if swap {
            // left>=up ? 2 : 3  <=>  !(up>left) ? 2 : 3
            let up_gt_left = _mm_cmpgt_epi16(up, left);
            _mm_or_si128(
                _mm_and_si128(up_gt_left, three_vec),
                _mm_andnot_si128(up_gt_left, two_vec),
            )
        } else {
            // up>=left ? 3 : 2  <=>  !(left>up) ? 3 : 2
            let left_gt_up = _mm_cmpgt_epi16(left, up);
            _mm_or_si128(
                _mm_and_si128(left_gt_up, two_vec),
                _mm_andnot_si128(left_gt_up, three_vec),
            )
        };

        let entry = _mm_max_epi16(e0, diag);
        // pentry = (e0 >= diag) ? pe0 : 1  <=>  !(diag>e0) ? pe0 : 1
        let diag_gt_e0 = _mm_cmpgt_epi16(diag, e0);
        let pentry = _mm_or_si128(
            _mm_and_si128(diag_gt_e0, one_vec),
            _mm_andnot_si128(diag_gt_e0, pe0),
        );

        unsafe {
            _mm_storeu_si128(d_out_base.add(i) as *mut __m128i, entry);
            _mm_storeu_si128(p_out_base.add(i) as *mut __m128i, pentry);
        }

        i += 8;
    }
}

/// [`nwalign_vectorized2`], but with its per-anti-diagonal fill step
/// replaced by explicit SSE2 intrinsics ([`fill_diagonal_sse2`]) on
/// x86-64, instead of leaving vectorization up to the compiler. Everything
/// else — anti-diagonal bookkeeping, boundary sentinels, ends-free
/// recalculation, traceback — is copied verbatim from that
/// already-validated function; only the fill step differs, and only on
/// x86-64 (falls back to the identical scalar loop otherwise).
///
/// This exists to test a specific hypothesis: `nwalign_vectorized2`
/// (scalar) measured ~25% *slower* than the row-major [`nwalign_endsfree`]
/// despite matching the reference's real algorithm exactly, because
/// nothing confirmed rustc/LLVM auto-vectorizes its fill step the way the
/// reference's C compiler does for `dploop_vec`/`dploop_vec_swap`. This
/// function removes that uncertainty by hand-writing the vectorized
/// instructions instead of hoping for them.
///
/// **Result: the hypothesis was half right.** Measured in isolation (many
/// realistic ~250bp/band=16 pairs back to back), this is genuinely ~26%
/// faster per call than the scalar anti-diagonal kernel — so the
/// auto-vectorization gap was real, and explicit SIMD does close it.
/// But wired into `sub.rs`'s `raw_align` and measured on the actual
/// 40,500-read-pair clustering workload, it made **no measurable
/// wall-clock difference** — the per-call win doesn't show up at the
/// whole-pipeline level, likely because a large fraction of comparisons
/// never reach the alignment kernel at all (the kmer-distance screen
/// upstream rejects them first) and/or memory bandwidth across
/// `cluster::b_compare`'s many parallel threads, not any one thread's
/// compute speed, is the actual bottleneck there. Not wired in as a result
/// — see `sub.rs`'s `raw_align` doc for the full story.
///
/// Validated against both `nwalign_vectorized2` (scalar) and the real
/// reference's fuzz corpus directly (`tests/align_vectorized2_simd.rs`),
/// covering every remainder size (`0..8`) for the SIMD/scalar-tail split,
/// not just whole-multiple-of-8 antidiagonal widths — plus a Miri run
/// (`examples/miri_smoke.rs`) confirming the `unsafe` pointer arithmetic in
/// [`fill_diagonal_sse2`] is genuinely memory-safe, not just "happens to
/// work" on this target/toolchain.
///
/// That test sweep also surfaced a real, pre-existing quirk in the
/// **reference itself**: for degenerate very-short inputs (either sequence
/// `<= 2`bp) with `band >= 1`, the real reference's own `nwalign_endsfree`
/// and `nwalign_vectorized2` sometimes disagree (confirmed by compiling
/// and running the actual unmodified reference C++ directly) — of no
/// practical relevance (real ASVs are never under 100bp) but worth
/// recording since an earlier round of this port's docs claimed the two
/// kernels "always agree", based on a 6000-case sample that happened never
/// to include a case this short.
pub fn nwalign_vectorized2_simd(
    s1_in: &[u8],
    s2_in: &[u8],
    match_in: i32,
    mismatch_in: i32,
    gap_p_in: i32,
    end_gap_p_in: i32,
    band_in: i32,
) -> (Vec<u8>, Vec<u8>) {
    let match_ = match_in as i64;
    let mismatch = mismatch_in as i64;
    let gap_p = gap_p_in as i64;
    let end_gap_p = end_gap_p_in as i64;

    let swap = s1_in.len() > s2_in.len();
    let (s1, s2): (&[u8], &[u8]) = if swap { (s2_in, s1_in) } else { (s1_in, s2_in) };
    let len1 = s1.len() as i64;
    let len2 = s2.len() as i64;

    let band: i64 = if band_in < 0 { len2 } else { band_in as i64 };

    let start_col: i64 = 1 + (1 + band.min(len1)) / 2;
    let ncol: i64 = 2 + start_col + (len2 - len1 + band).min(len2) / 2;
    let nrow: i64 = len1 + len2 + 1;
    let n_dp = (ncol * nrow) as usize;

    let (mut d, mut p, mut diag_buf) = VEC_SCRATCH.with(|s| {
        let mut s = s.borrow_mut();
        if s.0.len() < n_dp {
            s.0.resize(n_dp, 0);
            s.1.resize(n_dp, 0);
        }
        if s.2.len() < ncol as usize {
            s.2.resize(ncol as usize, 0);
        }
        (
            std::mem::take(&mut s.0),
            std::mem::take(&mut s.1),
            std::mem::take(&mut s.2),
        )
    });
    let at = |row: i64, col: i64| -> usize { (row * ncol + col) as usize };

    let fill_val: i16 = (i16::MIN as i64 / 2 - mismatch.min(gap_p).min(match_.min(0))) as i16;
    for row in 0..nrow {
        d[at(row, 0)] = fill_val;
        d[at(row, 1)] = fill_val;
        d[at(row, ncol - 2)] = fill_val;
        d[at(row, ncol - 1)] = fill_val;
    }

    d[at(0, start_col)] = 0;
    p[at(0, start_col)] = 0;

    {
        let mut row = 1i64;
        let mut col = start_col - 1;
        let mut d_free = end_gap_p;
        while row < 1 + band.min(len1) {
            d[at(row, col)] = d_free as i16;
            p[at(row, col)] = 3;
            if row % 2 == 0 {
                col -= 1;
            }
            row += 1;
            d_free += end_gap_p;
        }
    }

    {
        let mut row = 1i64;
        let mut col = start_col;
        let mut d_free = end_gap_p;
        while row < 1 + (band + len2 - len1).min(len2) {
            d[at(row, col)] = d_free as i16;
            p[at(row, col)] = 2;
            if row % 2 == 1 {
                col += 1;
            }
            row += 1;
            d_free += end_gap_p;
        }
    }

    let mut row = 2i64;
    let mut col_min = start_col;
    let mut col_max = start_col;
    let mut i_max = 0i64;
    let mut j_min = 0i64;
    let mut even = true;
    let mut recalc_left = false;
    let mut recalc_right = false;

    while row <= len1 + len2 {
        let fill_col_min = col_min;
        let fill_col_max = col_max;
        let even_off: i64 = if even { 1 } else { 0 };

        {
            let mut i = i_max;
            let mut j = j_min;
            let mut col = fill_col_min;
            while col <= fill_col_max {
                let sc = if s1[i as usize] == s2[j as usize] {
                    match_
                } else {
                    mismatch
                };
                diag_buf[col as usize] = (d[at(row - 2, col)] as i64 + sc) as i16;
                col += 1;
                i -= 1;
                j += 1;
            }
        }

        // Fill this anti-diagonal: SIMD for as many full 8-lane chunks as
        // fit, then the identical scalar loop for the remainder (and for
        // the whole range on non-x86-64 targets). See `fill_diagonal_sse2`'s
        // doc for why the pointer arithmetic here is safe.
        {
            let n = (fill_col_max - fill_col_min + 1) as usize;

            #[cfg(target_arch = "x86_64")]
            let n_simd = (n / 8) * 8;
            #[cfg(not(target_arch = "x86_64"))]
            let n_simd = 0usize;

            #[cfg(target_arch = "x86_64")]
            if n_simd > 0 {
                let d_ptr = d.as_mut_ptr();
                let p_ptr = p.as_mut_ptr();
                let diag_ptr = diag_buf.as_ptr();
                unsafe {
                    let left_base = d_ptr.add(at(row - 1, fill_col_min - even_off)) as *const i16;
                    let up_base = d_ptr.add(at(row - 1, fill_col_min + 1 - even_off)) as *const i16;
                    let diag_base = diag_ptr.add(fill_col_min as usize);
                    let d_out_base = d_ptr.add(at(row, fill_col_min));
                    let p_out_base = p_ptr.add(at(row, fill_col_min));
                    fill_diagonal_sse2(
                        left_base,
                        up_base,
                        diag_base,
                        d_out_base,
                        p_out_base,
                        n_simd,
                        gap_p as i16,
                        swap,
                    );
                }
            }

            let mut col = fill_col_min + n_simd as i64;
            while col <= fill_col_max {
                let left = d[at(row - 1, col - even_off)] as i64 + gap_p;
                let up = d[at(row - 1, col + 1 - even_off)] as i64 + gap_p;
                let diag = diag_buf[col as usize] as i64;
                let (entry, pentry) = if swap {
                    let (e0, pe0) = if left >= up { (left, 2) } else { (up, 3) };
                    if e0 >= diag {
                        (e0, pe0)
                    } else {
                        (diag, 1)
                    }
                } else {
                    let (e0, pe0) = if up >= left { (up, 3) } else { (left, 2) };
                    if e0 >= diag {
                        (e0, pe0)
                    } else {
                        (diag, 1)
                    }
                };
                d[at(row, col)] = entry as i16;
                p[at(row, col)] = pentry;
                col += 1;
            }
        }

        if row == band.min(len1) {
            col_min -= 1;
            i_max += 1;
            j_min -= 1;
        }
        if row == (band + len2 - len1).min(len2) {
            col_max += 1;
        }

        if end_gap_p > gap_p {
            if recalc_left {
                let d_free = d[at(row - 1, fill_col_min - even_off)] as i64 + end_gap_p;
                let cur = d[at(row, col_min)] as i64;
                if d_free > cur {
                    d[at(row, col_min)] = d_free as i16;
                    p[at(row, col_min)] = 2;
                } else if !swap && d_free == cur && p[at(row, col_min)] == 1 {
                    p[at(row, col_min)] = 2;
                } else if swap && d_free == cur && p[at(row, col_min)] != 2 {
                    p[at(row, col_min)] = 2;
                }
            }
            if i_max == len1 - 1 {
                recalc_left = true;
            }
            if recalc_right {
                let up_col = fill_col_min + 1 - even_off + (col_max - col_min);
                let d_free = d[at(row - 1, up_col)] as i64 + end_gap_p;
                let cur = d[at(row, col_max)] as i64;
                if d_free > cur {
                    d[at(row, col_max)] = d_free as i16;
                    p[at(row, col_max)] = 3;
                } else if !swap && d_free == cur && p[at(row, col_max)] != 3 {
                    p[at(row, col_max)] = 3;
                } else if swap && d_free == cur && p[at(row, col_max)] == 1 {
                    p[at(row, col_max)] = 3;
                }
            }
            if (row + 1) / 2 + col_max - start_col == len2 {
                recalc_right = true;
            }
        }

        if row < band && row < len1 {
            if even {
                col_min -= 1;
            }
            i_max += 1;
        } else if i_max < len1 - 1 {
            if band % 2 == 0 {
                if even {
                    j_min += 1;
                } else {
                    i_max += 1;
                }
            } else {
                if even {
                    col_min -= 1;
                    i_max += 1;
                } else {
                    col_min += 1;
                    j_min += 1;
                }
            }
        } else {
            if !even {
                col_min += 1;
            }
            j_min += 1;
        }

        if row < (band + len2 - len1).min(len2) {
            if !even {
                col_max += 1;
            }
        } else if (row + 1) / 2 + col_max - start_col < len2 {
            if (band + len2 - len1) % 2 == 0 {
                if even {
                    col_max -= 1;
                } else {
                    col_max += 1;
                }
            }
        } else if even {
            col_max -= 1;
        }

        row += 1;
        even = !even;
    }

    let mut al0: Vec<u8> = Vec::new();
    let mut al1: Vec<u8> = Vec::new();
    let mut i = len1;
    let mut j = len2;
    while i > 0 || j > 0 {
        let col = (2 * start_col + j - i) / 2;
        match p[at(i + j, col)] {
            1 => {
                i -= 1;
                j -= 1;
                al0.push(s1[i as usize]);
                al1.push(s2[j as usize]);
            }
            2 => {
                j -= 1;
                al0.push(GAP);
                al1.push(s2[j as usize]);
            }
            3 => {
                i -= 1;
                al0.push(s1[i as usize]);
                al1.push(GAP);
            }
            _ => panic!("N-W Align out of range."),
        }
    }
    al0.reverse();
    al1.reverse();

    VEC_SCRATCH.with(|s| {
        let mut s = s.borrow_mut();
        s.0 = d;
        s.1 = p;
        s.2 = diag_buf;
    });

    if swap {
        (al1, al0)
    } else {
        (al0, al1)
    }
}

/* =========================================================================
Compressed substitution representation (nwalign_endsfree.cpp's al2subs/sub_new)
========================================================================= */

/// Sentinel in `Sub::map` marking a `raw0` position that aligns to a gap
/// (`GAP_GLYPH`, `dada.h:31`).
pub const GAP_GLYPH: u16 = 9999;

/// Compressed substitutions of `raw1` relative to `raw0` for one alignment.
#[derive(Clone, Debug)]
pub struct Sub {
    /// Number of substitutions.
    pub nsubs: usize,
    /// Length of `raw0` (number of non-gap positions in the aligned `raw0`).
    pub len0: usize,
    /// For each `raw0` position, the aligned `raw1` index or [`GAP_GLYPH`]. (`len0`)
    pub map: Vec<u16>,
    /// `raw0` positions of each substitution. (`nsubs`)
    pub pos: Vec<u16>,
    /// Reference nucleotide (encoded) at each substitution. (`nsubs`)
    pub nt0: Vec<u8>,
    /// Aligned nucleotide (encoded) at each substitution. (`nsubs`)
    pub nt1: Vec<u8>,
    /// `raw0` quality at each substitution, if qualities were available.
    pub q0: Option<Vec<u8>>,
    /// `raw1` quality at each substitution, if qualities were available.
    pub q1: Option<Vec<u8>>,
}

#[inline]
fn is_nt(c: u8) -> bool {
    matches!(c, 1 | 2 | 3 | 4 | 5)
}

/// The actual `al2subs` computation (`nwalign_endsfree.cpp:570`), filling
/// caller-provided `map`/`pos`/`nt0`/`nt1` buffers (cleared and resized/
/// filled in place, not freshly allocated) instead of returning a `Sub`
/// directly. Returns `(len0, nsubs)`.
///
/// Factored out so the hot clustering path (`cluster::compare_lambda_hamming`)
/// can reuse a thread-local scratch `map`/`pos`/`nt0`/`nt1` across many calls
/// instead of paying 4 fresh heap allocations per raw compared — every raw
/// aligned during clustering builds and immediately discards a `Sub` (only
/// `nsubs` and the `map`/`pos`/`nt0`/`nt1` needed briefly to compute λ ever
/// outlive that one comparison), so those 4 allocations were pure per-call
/// churn. [`al2subs`] itself (used by tests, `dada::transition_matrix`, and
/// anywhere else a real owned `Sub` is wanted) is unaffected — it just calls
/// this with fresh `Vec`s, identical to what it always computed.
pub(crate) fn al2subs_into(
    al0: &[u8],
    al1: &[u8],
    map: &mut Vec<u16>,
    pos: &mut Vec<u16>,
    nt0: &mut Vec<u8>,
    nt1: &mut Vec<u8>,
) -> (usize, usize) {
    let align_length = al0.len();

    // First pass: sizes.
    let mut len0 = 0usize;
    let mut nsubs = 0usize;
    for i in 0..align_length {
        let (a0, a1) = (al0[i], al1[i]);
        if is_nt(a0) {
            len0 += 1;
        }
        if is_nt(a0) && is_nt(a1) && a0 != a1 && a0 != 5 && a1 != 5 {
            nsubs += 1;
        }
    }

    map.clear();
    map.resize(len0, 0);
    pos.clear();
    nt0.clear();
    nt1.clear();

    // Second pass: fill map + substitutions.
    let mut i0: i64 = -1;
    let mut i1: i64 = -1;
    for i in 0..align_length {
        let (a0, a1) = (al0[i], al1[i]);
        let (is0, is1) = (is_nt(a0), is_nt(a1));
        if is0 {
            i0 += 1;
        }
        if is1 {
            i1 += 1;
        }
        if is0 {
            map[i0 as usize] = if is1 { i1 as u16 } else { GAP_GLYPH };
        }
        if is0 && is1 && a0 != a1 && a0 != 5 && a1 != 5 {
            pos.push(i0 as u16);
            nt0.push(a0);
            nt1.push(a1);
        }
    }

    (len0, nsubs)
}

/// Build a [`Sub`] from an aligned pair (internal-encoded, gaps as `-`), recording
/// substitutions of `al1` relative to `al0` (`al2subs`, `nwalign_endsfree.cpp:570`).
pub fn al2subs(al0: &[u8], al1: &[u8]) -> Sub {
    let mut map = Vec::new();
    let mut pos = Vec::new();
    let mut nt0 = Vec::new();
    let mut nt1 = Vec::new();
    let (len0, nsubs) = al2subs_into(al0, al1, &mut map, &mut pos, &mut nt0, &mut nt1);
    Sub {
        nsubs,
        len0,
        map,
        pos,
        nt0,
        nt1,
        q0: None,
        q1: None,
    }
}

/// Alignment dispatch parameters (mirrors `raw_align`/`sub_new`'s flags,
/// `nwalign_endsfree.cpp:10`/`:642`). Grouped into a struct rather than the
/// reference's 10+ positional arguments — a struct maps just as directly onto
/// a future R-facing wrapper's named arguments, and is far less error-prone to
/// call correctly. `SSE` is omitted: the reference's SSE-selected kmer-distance
/// kernels aren't ported yet (Phase 1's kmer functions are scalar-only), so
/// there's nothing for it to select between here.
#[derive(Clone, Copy, Debug)]
pub struct AlignParams {
    pub match_: i32,
    pub mismatch: i32,
    pub gap_p: i32,
    pub homo_gap_p: i32,
    pub use_kmers: bool,
    pub kdist_cutoff: f64,
    pub band: i32,
    pub vectorized_alignment: bool,
    pub gapless: bool,
}

/// Kmer-screened, banded alignment dispatch (`raw_align`, `nwalign_endsfree.cpp:10`).
///
/// Returns `None` when the kmer pre-screen rejects the pair
/// (`use_kmers && kdist > kdist_cutoff`) — the caller (`sub_new`) propagates
/// that into a `None` `Sub`, matching the reference's nullable `Sub*`.
///
/// `vectorized_alignment` dispatches to the scalar `nwalign_endsfree` — a
/// deliberate stand-in for the reference's real kernel in this branch,
/// [`crate::align::nwalign_vectorized2`] (its anti-diagonal DP
/// arrangement, dada2's real `dada.R` default). That function is fully
/// ported and validated (byte-identical to the real dada2 reference across
/// 6000 randomized cases, and to this port's own `nwalign_endsfree` too) but
/// is **not** wired in here: measured on a 40,500-read-pair stress
/// dataset, it was ~25% *slower* than this scalar stand-in, not faster —
/// unlike the reference, where the anti-diagonal arrangement lets the C
/// compiler auto-vectorize the inner loop, nothing here confirms rustc/LLVM
/// does the same for the equivalent Rust code, and the anti-diagonal
/// bookkeeping itself (phase transitions, two passes per row, ends-free
/// boundary recalculation) is real, non-vectorized overhead the row-major
/// kernel doesn't pay.
///
/// That auto-vectorization gap was then closed for real: hand-written SSE2
/// intrinsics ([`crate::align::nwalign_vectorized2_simd`]) measured ~26%
/// faster than the scalar anti-diagonal kernel *per call* in isolation —
/// but wiring it in here (temporarily, to measure the real effect) showed
/// **no measurable wall-clock change** on the same 40,500-read-pair stress
/// dataset, likely because many comparisons never reach the alignment
/// kernel at all (screened out by the kmer-distance check above) and/or
/// memory bandwidth across `cluster::b_compare`'s many parallel threads,
/// not per-thread compute, is the actual bottleneck at that point. Kept
/// unwired for the same reason as the scalar anti-diagonal kernel: fully
/// ported, Miri-validated for memory safety, and tested, just not an active
/// default.
///
/// The 4×4 score matrix is built via [`build_score_cached`] rather than
/// [`crate::align::build_score`] directly, and only in the branches that
/// actually need it (the gapless path never touches it at all) — this
/// function is called once per raw compared during clustering with the
/// same fixed `match_`/`mismatch` for an entire run, so rebuilding a fresh
/// matrix on every single call (as this used to do unconditionally, even
/// along the gapless path that never used the result) was pure waste.
pub fn raw_align(raw0: &Raw, raw1: &Raw, p: &AlignParams) -> Option<(Vec<u8>, Vec<u8>)> {
    let kdist = if p.use_kmers {
        kmer_dist(
            raw0.kmer
                .as_ref()
                .expect("use_kmers requires precomputed kmer vectors"),
            raw0.length(),
            raw1.kmer
                .as_ref()
                .expect("use_kmers requires precomputed kmer vectors"),
            raw1.length(),
            KMER_SIZE,
        )
    } else {
        0.0
    };
    let kodist = if p.use_kmers && p.gapless {
        kord_dist(
            raw0.kord
                .as_ref()
                .expect("gapless requires precomputed kord vectors"),
            raw0.length(),
            raw1.kord
                .as_ref()
                .expect("gapless requires precomputed kord vectors"),
            raw1.length(),
            KMER_SIZE,
        )
    } else {
        -1.0
    };

    if p.use_kmers && kdist > p.kdist_cutoff {
        return None;
    }

    if p.band == 0 || (p.gapless && kodist == kdist) {
        Some(nwalign_gapless(&raw0.seq, &raw1.seq))
    } else if p.vectorized_alignment {
        let score = build_score_cached(p.match_, p.mismatch);
        Some(nwalign_endsfree(
            &raw0.seq, &raw1.seq, &score, p.gap_p, p.band,
        ))
    } else if p.homo_gap_p != p.gap_p && p.homo_gap_p <= 0 {
        let score = build_score_cached(p.match_, p.mismatch);
        Some(nwalign_endsfree_homo(
            &raw0.seq,
            &raw1.seq,
            &score,
            p.gap_p,
            p.homo_gap_p,
            p.band,
        ))
    } else {
        let score = build_score_cached(p.match_, p.mismatch);
        Some(nwalign_endsfree(
            &raw0.seq, &raw1.seq, &score, p.gap_p, p.band,
        ))
    }
}

/// Align `raw0`->`raw1` and build the [`Sub`], attaching qualities when both raws
/// carry them (`sub_new`, `nwalign_endsfree.cpp:642`). Returns `None` when
/// [`raw_align`]'s kmer screen rejects the pair (mirrors the reference's
/// nullable `Sub*` for "outside kmer threshold").
pub fn sub_new(raw0: &Raw, raw1: &Raw, p: &AlignParams) -> Option<Sub> {
    let (al0, al1) = raw_align(raw0, raw1, p)?;
    let mut sub = al2subs(&al0, &al1);

    if let (Some(q0r), Some(q1r)) = (raw0.qual.as_ref(), raw1.qual.as_ref()) {
        let mut q0 = Vec::with_capacity(sub.nsubs);
        let mut q1 = Vec::with_capacity(sub.nsubs);
        for s in 0..sub.nsubs {
            let pos = sub.pos[s] as usize;
            q0.push(q0r[pos]);
            q1.push(q1r[sub.map[pos] as usize]);
        }
        sub.q0 = Some(q0);
        sub.q1 = Some(q1);
    }

    Some(sub)
}
