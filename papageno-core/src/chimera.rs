//! De novo bimera (two-parent chimera) detection, matching `chimera.cpp`'s
//! `C_is_bimera`/`C_table_bimera2` and their R wrappers in `R/chimeras.R`
//! (`isBimera`/`isBimeraDenovo`/`isBimeraDenovoTable`).
//!
//! A bimera is a sequence whose left portion matches one "parent" sequence
//! and whose right portion matches a *different* parent — the two-parent
//! model dada2 screens de novo ASVs for. The core question `is_bimera`
//! answers: scanning every candidate parent independently, is there *some*
//! parent whose left-side coverage of the query, plus *some* (possibly
//! different) parent's right-side coverage, together account for the whole
//! query length?
//!
//! Reuses already-validated machinery directly: [`crate::align::nwalign_endsfree`]
//! for the alignment (`chimera.cpp` calls `nwalign_vectorized2` with
//! `end_gap_p=0` — the same "ends-free, single gap penalty, `band=max_shift`"
//! parameterization `nwalign_endsfree` already covers, and the scalar/
//! vectorized equivalence this port already relies on elsewhere, e.g.
//! `align.rs`'s module doc), and [`crate::merge::eval_pair`] for
//! `get_ham_endsfree` (the two are the same algorithm: scan past terminal
//! gaps on both sides, then count mismatches+indels in what's left — byte
//! comparisons that work identically on internal-encoded or ACGT-decoded
//! input, so no `int2nt` round-trip is needed here).

use crate::align::{nwalign_endsfree, Score};
use crate::merge::eval_pair;
use crate::sequence::GAP;

/// Left/right ends-free coverage of a query (`al0`) by one candidate parent
/// (`al1`), matching `get_lr` (`chimera.cpp:228-269`) exactly — including a
/// genuine integer-overflow quirk in the reference's right-side scan (see
/// below), reproduced deliberately rather than "fixed", consistent with this
/// port's overall approach to the reference.
///
/// `left`: ends-free-credited parent gap run at the query's start (up to
/// `max_shift` alignment positions), plus however many further positions
/// exactly match before the first mismatch/internal gap. `right` is the
/// mirror image from the query's end. `left_oo`/`right_oo` extend `left`/
/// `right` by tolerating exactly one further mismatch/gap (only meaningful
/// when `allow_one_off`; left at `0` otherwise, matching the reference's own
/// uninitialized-unless-requested out-parameters).
///
/// **Reference quirk, reproduced exactly**: the right-side scan's ends-free
/// budget check is `pos > (len - max_shift)`, computed in the reference with
/// `len` as `size_t` (unsigned) and `max_shift` as `int` — when
/// `max_shift > len` (only possible for sequences shorter than the default
/// `max_shift=16`, never a real full-length ASV) this subtraction wraps
/// around to a huge unsigned value, silently disabling that credit on the
/// right side only (the left side's equivalent check, `pos < max_shift`, has
/// no such wraparound). Reproduced here with the same wrapping arithmetic
/// (`u64::wrapping_sub`) rather than clamping it away.
pub fn get_lr(al0: &[u8], al1: &[u8], allow_one_off: bool, max_shift: i64) -> (i64, i64, i64, i64) {
    debug_assert_eq!(al0.len(), al1.len());
    let len = al0.len() as i64;

    let mut left = 0i64;
    let mut pos = 0i64;
    while pos < len && al0[pos as usize] == GAP {
        pos += 1;
    }
    while pos < len && al1[pos as usize] == GAP && pos < max_shift {
        pos += 1;
        left += 1;
    }
    while pos < len && al0[pos as usize] == al1[pos as usize] {
        pos += 1;
        left += 1;
    }
    let mut left_oo = 0i64;
    if allow_one_off {
        left_oo = left;
        pos += 1;
        if pos < len && al0[pos as usize] != GAP {
            left_oo += 1;
        }
        while pos < len && al0[pos as usize] == al1[pos as usize] {
            pos += 1;
            left_oo += 1;
        }
    }

    // `len - max_shift`, matching the reference's own unsigned-wraparound
    // arithmetic (see doc above) rather than a saturating/checked subtract.
    let right_threshold = (len as u64).wrapping_sub(max_shift as u64);

    let mut right = 0i64;
    let mut pos = len - 1;
    while pos >= 0 && al0[pos as usize] == GAP {
        pos -= 1;
    }
    while pos >= 0 && al1[pos as usize] == GAP && (pos as u64) > right_threshold {
        pos -= 1;
        right += 1;
    }
    while pos >= 0 && al0[pos as usize] == al1[pos as usize] {
        pos -= 1;
        right += 1;
    }
    let mut right_oo = 0i64;
    if allow_one_off {
        right_oo = right;
        pos -= 1;
        if pos >= 0 && al0[pos as usize] != GAP {
            right_oo += 1;
        }
        while pos >= 0 && al0[pos as usize] == al1[pos as usize] {
            pos -= 1;
            right_oo += 1;
        }
    }

    (left, right, left_oo, right_oo)
}

/// Is `query` a two-parent bimera of some combination of `parents`, matching
/// `C_is_bimera` (`chimera.cpp:18-58`)?
///
/// Scans every parent once, independently tracking the *best* left-coverage
/// and *best* right-coverage seen so far across *all* parents (so the
/// winning "left parent" and "right parent" can be two different sequences)
/// — a parent whose alignment leaves `left+right >= query.len()` on its own
/// is tossed (it's just an identical/pure-shift/internal-indel match, not
/// evidence of a two-parent chimera). Returns as soon as the running maxima
/// cover the whole query (matching the reference's own early-exit loop —
/// harmless, since the answer can only become `true`, never revert).
///
/// `allow_one_off` additionally tracks separate "one mismatch/indel
/// tolerated" maxima, gated by `get_ham_endsfree(al0,al1) >=
/// min_one_off_par_dist` (via [`eval_pair`]'s `mismatches+indels` sum) —
/// only parents sufficiently diverged from the query are trusted for the
/// one-off model, matching the reference's own `min_one_off_par_dist` gate.
///
/// `query`/`parents` are internal-encoded (or any single consistent
/// alphabet — `get_lr`/`eval_pair` only compare bytes for equality/gap-ness).
pub fn is_bimera(
    query: &[u8],
    parents: &[&[u8]],
    allow_one_off: bool,
    min_one_off_par_dist: u32,
    score: &Score,
    gap_p: i32,
    max_shift: i64,
) -> bool {
    let sq_len = query.len() as i64;

    let mut max_left = 0i64;
    let mut max_right = 0i64;
    let mut oo_max_left = 0i64;
    let mut oo_max_right = 0i64;
    let mut oo_max_left_oo = 0i64;
    let mut oo_max_right_oo = 0i64;

    for &parent in parents {
        let (al0, al1) = nwalign_endsfree(query, parent, score, gap_p, max_shift as i32);
        let (left, right, left_oo, right_oo) = get_lr(&al0, &al1, allow_one_off, max_shift);

        if left + right >= sq_len {
            continue; // Toss id/pure-shift/internal-indel "parents".
        }
        if left > max_left {
            max_left = left;
        }
        if right > max_right {
            max_right = right;
        }

        if allow_one_off {
            let ham = eval_pair(&al0, &al1);
            if (ham.mismatches + ham.indels) >= min_one_off_par_dist {
                if left > oo_max_left {
                    oo_max_left = left;
                }
                if right > oo_max_right {
                    oo_max_right = right;
                }
                if left_oo > oo_max_left_oo {
                    oo_max_left_oo = left_oo;
                }
                if right_oo > oo_max_right_oo {
                    oo_max_right_oo = right_oo;
                }
            }
        }

        if max_left + max_right >= sq_len {
            return true;
        }
        if allow_one_off
            && (oo_max_left + oo_max_right_oo >= sq_len || oo_max_left_oo + oo_max_right >= sq_len)
        {
            return true;
        }
    }
    false
}

/// Flags each sequence in a collection as a de novo bimera or not, matching
/// `isBimeraDenovo` (`chimeras.R:105-154`)'s per-sequence parent selection
/// wrapped around [`is_bimera`].
///
/// `unqs` is `(sequence, abundance)` pairs, in any order (matches the
/// reference: candidate parents are chosen purely by abundance threshold,
/// not input order — and a sequence can never be its own parent, since that
/// would require `abundance > min_fold_parent_over_abundance * abundance`,
/// impossible for the reference's/dada2's always-`>=1` fold thresholds).
/// Returns one flag per input sequence, in the same order as `unqs`.
pub fn is_bimera_denovo(
    unqs: &[(Vec<u8>, u32)],
    min_fold_parent_over_abundance: f64,
    min_parent_abundance: u32,
    allow_one_off: bool,
    min_one_off_par_dist: u32,
    score: &Score,
    gap_p: i32,
    max_shift: i64,
) -> Vec<bool> {
    unqs.iter()
        .map(|(sq, abund)| {
            let pars: Vec<&[u8]> = unqs
                .iter()
                .filter(|(_, a)| {
                    (*a as f64) > min_fold_parent_over_abundance * (*abund as f64)
                        && *a > min_parent_abundance
                })
                .map(|(s, _)| s.as_slice())
                .collect();
            if pars.len() < 2 {
                false
            } else {
                is_bimera(
                    sq,
                    &pars,
                    allow_one_off,
                    min_one_off_par_dist,
                    score,
                    gap_p,
                    max_shift,
                )
            }
        })
        .collect()
}

/// Per-sample-then-consensus bimera detection on a full sequence table,
/// matching `C_table_bimera2` (`chimera.cpp:179-192`, the `BimeraTableParallel`
/// worker) — the engine behind dada2's own default `removeBimeraDenovo`
/// method ("consensus"/`isBimeraDenovoTable`).
///
/// For each sequence (table column) `j`, checks every sample (row) `i` where
/// `j` is present (`abundance>0`): within that sample, candidate parents `k`
/// are exactly those with `counts[i][k] > min_fold_parent_over_abundance *
/// counts[i][j] && counts[i][k] >= min_parent_abundance` (evaluated fresh
/// per sample, since abundances vary sample to sample), and [`is_bimera`]
/// decides whether `j` is bimeric of those candidates in that sample.
/// Returns, per sequence, `(nflag, nsam)`: how many samples flagged it
/// bimeric, and how many samples it was present in at all — mirroring
/// `C_table_bimera2`'s own `nflag`/`nsam` return columns, since
/// `isBimeraDenovoTable`'s consensus vote needs both, not just a bool.
///
/// No explicit "need at least 2 candidate parents" guard: a single eligible
/// parent's own alignment is always tossed by [`is_bimera`]'s own
/// `left+right < query.len()` invariant whenever it isn't itself an
/// id/pure-shift match, so it can never single-handedly reach
/// `max_left+max_right >= query.len()` — [`is_bimera`] already handles 0/1
/// candidate parents correctly (returning `false`) with no special-casing
/// needed here.
///
/// **Simplification, no effect on the result**: the reference caches each
/// (query, parent) pair's alignment/`get_lr` result across samples (since it
/// depends only on the two sequences, not which sample is asking) — a pure
/// performance optimization. This port instead re-evaluates each sample
/// independently via [`is_bimera`], which is mathematically identical (the
/// same two sequences always align the same way) — just not cached.
///
/// `counts[sample][sequence]` (row-major: one inner `Vec` per sample,
/// matching a sequence table's rows) must have the same column count as
/// `seqs.len()`.
pub fn table_bimera(
    counts: &[Vec<u32>],
    seqs: &[&[u8]],
    min_fold_parent_over_abundance: f64,
    min_parent_abundance: u32,
    allow_one_off: bool,
    min_one_off_par_dist: u32,
    score: &Score,
    gap_p: i32,
    max_shift: i64,
) -> Vec<(u32, u32)> {
    let ncol = seqs.len();
    for row in counts {
        assert_eq!(row.len(), ncol, "counts row width must match seqs.len()");
    }

    (0..ncol)
        .map(|j| {
            let mut nflag = 0u32;
            let mut nsam = 0u32;
            for row in counts {
                if row[j] == 0 {
                    continue;
                }
                nsam += 1;
                let pars: Vec<&[u8]> = (0..ncol)
                    .filter(|&k| {
                        (row[k] as f64) > min_fold_parent_over_abundance * (row[j] as f64)
                            && row[k] >= min_parent_abundance
                    })
                    .map(|k| seqs[k])
                    .collect();
                if is_bimera(
                    seqs[j],
                    &pars,
                    allow_one_off,
                    min_one_off_par_dist,
                    score,
                    gap_p,
                    max_shift,
                ) {
                    nflag += 1;
                }
            }
            (nflag, nsam)
        })
        .collect()
}

/// The consensus vote atop [`table_bimera`], matching `isBimeraDenovoTable`
/// (`chimeras.R:220-248`): a sequence is a bimera if it was flagged in
/// *every* sample it appeared in, or in at least `min_sample_fraction` of
/// the samples once `ignore_n_negatives` unflagged samples are excused
/// (`nflag >= nsam || (nflag > 0 && nflag >= (nsam-ignoreN)*minFrac)`,
/// verbatim).
pub fn is_bimera_denovo_table(
    counts: &[Vec<u32>],
    seqs: &[&[u8]],
    min_sample_fraction: f64,
    ignore_n_negatives: f64,
    min_fold_parent_over_abundance: f64,
    min_parent_abundance: u32,
    allow_one_off: bool,
    min_one_off_par_dist: u32,
    score: &Score,
    gap_p: i32,
    max_shift: i64,
) -> Vec<bool> {
    table_bimera(
        counts,
        seqs,
        min_fold_parent_over_abundance,
        min_parent_abundance,
        allow_one_off,
        min_one_off_par_dist,
        score,
        gap_p,
        max_shift,
    )
    .into_iter()
    .map(|(nflag, nsam)| {
        nflag >= nsam
            || (nflag > 0
                && (nflag as f64) >= (nsam as f64 - ignore_n_negatives) * min_sample_fraction)
    })
    .collect()
}
