//! The clustering algorithm itself, matching dada2's `cluster.cpp`:
//! `b_compare` (align + λ + comparison pruning), `b_shuffle2` (reassign raws
//! to their best cluster), and `b_bud` (spawn a new cluster from the most
//! significant outlier raw). `containers.rs` has the Bi housekeeping
//! (`bi_add_raw`/`bi_pop_raw`/`bi_assign_center`/`bi_census`) since they
//! operate purely on `Bi`/`Raw` data, not the clustering logic.
//!
//! ## The `Bi::raws[0] == center` invariant
//!
//! `b_bud`'s `for r in 1..nraw` (skip `r=0`, "the center") and `b_shuffle2`'s
//! swap-remove-safe backward iteration both assume a cluster's center is
//! always at position 0 of its raw list. In the reference this isn't
//! Rust-specific bookkeeping — it *emerges* from three real facts about the
//! C code: (1) a freshly-budded cluster's center is the one raw it's created
//! with, trivially at position 0; (2) the initial cluster (`bi[0]`) adds every
//! input raw in input order, so its center (chosen by `bi_assign_center` as
//! the most-abundant raw) lands at position 0 *only if the caller's input is
//! already sorted by abundance descending* — which is dada2's real,
//! documented dereplication convention, not an accident; (3) a center is
//! never popped (`b_shuffle2` explicitly skips it), so the swap-remove used
//! elsewhere never disturbs position 0. `containers.rs`'s `bi_assign_center`
//! asserts this explicitly rather than relying on it silently holding.

use crate::align::{al2subs_into, raw_align, sub_new, AlignParams, GAP_GLYPH};
use crate::pvalue::{calc_pa, compute_lambda_from_parts, get_pa};
use crate::sequence::{bi_add_raw, bi_assign_center, bi_census, Bi, Comparison, Raw, B};
use rayon::prelude::*;
use std::cell::RefCell;

/// Below this many raws, `b_compare` runs its plain sequential loop instead
/// of dispatching through rayon, since thread-pool dispatch has real
/// overhead that isn't worth paying for a handful of comparisons.
const PARALLEL_THRESHOLD: usize = 256;

thread_local! {
    // (map, pos, nt0, nt1, tvec, qind) -- see `compare_lambda_hamming`'s doc.
    static COMPARE_SCRATCH: RefCell<(Vec<u16>, Vec<u16>, Vec<u8>, Vec<u8>, Vec<usize>, Vec<usize>)> =
        const { RefCell::new((Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new())) };
}

/// Fused `sub_new` + `compute_lambda` for one raw pair, reusing thread-local
/// scratch buffers (`sub::al2subs_into`'s `map`/`pos`/`nt0`/`nt1`,
/// `lambda::compute_lambda_from_parts`'s `tvec`/`qind`) across calls instead
/// of allocating 6 fresh `Vec`s every time. Used by [`compare_one`] — the
/// hot clustering path, called once per raw compared per bud — in place of
/// building and immediately discarding a full owned `Sub`: nothing
/// downstream of one comparison's λ/hamming ever reads anything else off a
/// `Sub` (not even `q0`/`q1`, which `compute_lambda` never touches — see
/// `sub_new`'s doc), so that struct and its four heap allocations were pure
/// per-call churn on this path. `sub_new`/`al2subs`/`compute_lambda`
/// themselves are unchanged and still used everywhere else (tests,
/// `dada::transition_matrix`) — this is a hot-path-only fast path, not a
/// replacement.
///
/// Returns `None` exactly when `raw_align`'s kmer screen rejects the pair
/// (mirroring `sub_new`'s own `None`).
fn compare_lambda_hamming(
    raw0: &Raw,
    raw1: &Raw,
    align: &AlignParams,
    errmat: &[Vec<f64>],
    use_quals: bool,
) -> Option<(f64, u32)> {
    let (al0, al1) = raw_align(raw0, raw1, align)?;
    COMPARE_SCRATCH.with(|s| {
        let mut s = s.borrow_mut();
        let (map, pos, nt0, nt1, tvec, qind) = &mut *s;
        let (_len0, nsubs) = al2subs_into(&al0, &al1, map, pos, nt0, nt1);
        let lambda = compute_lambda_from_parts(
            raw1, nsubs, pos, map, nt0, nt1, errmat, use_quals, tvec, qind,
        );
        Some((lambda, nsubs as u32))
    })
}

/// One raw's independent work within a single `b_compare` call: alignment +
/// λ, computed purely from `b`'s state as it was at the *start* of this
/// `b_compare` call (see [`b_compare`]'s doc for why that snapshot is safe).
struct RawResult {
    lambda: f64,
    /// `Raw::e_minmax` as read before this call touched anything — nothing
    /// else in a single `b_compare` call ever mutates another index's
    /// `e_minmax`, so reading it up front and applying the gate afterward is
    /// exactly equivalent to reading it in place, sequentially.
    e_minmax_before: f64,
    /// `Some(nsubs)` iff a real comparison was computed (mirrors the old
    /// `Option<Sub>`'s `Some`-ness exactly) — see [`compare_lambda_hamming`]'s
    /// doc for why only `nsubs` needs to survive past this raw's comparison.
    hamming: Option<u32>,
    aligned: bool,
    shrouded: bool,
}

/// The per-raw work `b_compare` does for one `index` — alignment + λ — with
/// no dependency on any other raw's result. Pulled out so it can run either
/// sequentially or via `rayon`, unchanged.
fn compare_one(
    raw_index: usize,
    b: &B,
    center_snapshot: &Raw,
    center_reads: u32,
    errmat: &[Vec<f64>],
    align: &AlignParams,
    greedy: bool,
) -> RawResult {
    let raw = &b.raws[raw_index];
    let (raw_reads, raw_lock) = (raw.reads, raw.lock);

    let (result, aligned, shrouded) = if greedy && raw_reads > center_reads {
        (None, false, false)
    } else if greedy && raw_lock {
        (None, false, false)
    } else {
        let r = compare_lambda_hamming(center_snapshot, raw, align, errmat, b.use_quals);
        let shrouded = r.is_none();
        (r, true, shrouded)
    };

    // Matches `compute_lambda`'s own `None`-sub -> `0.0` short circuit
    // (`pval.cpp:98-100`) for the greedy-skip / kmer-screen-rejected cases.
    let (lambda, hamming) = match result {
        Some((lambda, hamming)) => (lambda, Some(hamming)),
        None => (0.0, None),
    };

    RawResult {
        lambda,
        e_minmax_before: raw.e_minmax,
        hamming,
        aligned,
        shrouded,
    }
}

/// Align every raw in `b` to cluster `i`'s center, computing λ for each, and
/// store a [`Comparison`] wherever it's "potentially useful" — pruned by
/// `E_minmax` exactly as the reference does, which is load-bearing: it's
/// what limits which clusters `b_shuffle2` can even consider for each raw
/// (`b_compare`, `cluster.cpp:13`).
///
/// `kdist_cutoff` inside `align` should be `1.0` for the very first call
/// (`i == 0`, right after `b_new`) — that's what the reference hardcodes
/// (`Rmain.cpp:309`), and it's what guarantees every raw gets a valid,
/// non-screened comparison before anything reads `Raw::comp`/`Raw::e_minmax`
/// (see `containers.rs`'s doc on `Raw::comp`).
///
/// **Parallelized over raws** (mirroring the reference's own
/// RcppParallel-based `multithread=` option — this is dada2's actual
/// intended parallelism boundary, not a novel restructuring): each raw's
/// alignment/λ computation ([`compare_one`]) reads only `center_snapshot`
/// (already a private clone), its own `b.raws[index]`, and shared
/// read-only inputs (`errmat`, `align`) — no raw's computation depends on
/// any other raw's result or on anything this call mutates. The actual
/// mutations (`b.nalign`/`b.nshroud`, `Raw::e_minmax`/`Raw::comp`,
/// `Bi::comp`/`Bi::self_lambda`) are applied afterward in a single
/// sequential pass, in raw-index order — that ordering is load-bearing:
/// cluster 0's `comp` vec must end up with exactly one entry per raw *in
/// raw-index order* (see this module's doc on `b_shuffle2`), which a
/// naive "push from whichever thread finishes first" approach would break.
/// `rayon`'s `.collect()` from a `par_iter` preserves input order, so the
/// sequential apply pass sees results in the same order the plain
/// sequential loop always did — the parallel and sequential versions are
/// therefore guaranteed to produce byte-identical output (also checked
/// directly, not just argued: `tests/cluster_parallel.rs`).
pub fn b_compare(b: &mut B, i: usize, errmat: &[Vec<f64>], align: &AlignParams, greedy: bool) {
    b_compare_with_threshold(b, i, errmat, align, greedy, PARALLEL_THRESHOLD)
}

/// `b_compare`'s actual implementation, taking the parallel/sequential
/// threshold explicitly so tests can force either path directly and diff
/// their output (`tests/cluster_parallel.rs`) — the choice of threshold
/// value is a pure performance tuning knob, never a behavioral one, so
/// exposing it here doesn't widen this function's real contract.
pub fn b_compare_with_threshold(
    b: &mut B,
    i: usize,
    errmat: &[Vec<f64>],
    align: &AlignParams,
    greedy: bool,
    parallel_threshold: usize,
) {
    // Snapshot the center: sub_new/compute_lambda only ever read the center's
    // fields, but Rust's borrow checker can't see that statically when the
    // loop below also mutates b.raws[index] (which could alias the center).
    let center_snapshot = b.raws[b.bis[i].center_idx()].clone();
    let center_reads = center_snapshot.reads;
    let center_raw_index = center_snapshot.index;
    let nraw = b.nraw();

    let results: Vec<RawResult> = if nraw >= parallel_threshold {
        (0..nraw)
            .into_par_iter()
            .map(|index| {
                compare_one(
                    index,
                    b,
                    &center_snapshot,
                    center_reads,
                    errmat,
                    align,
                    greedy,
                )
            })
            .collect()
    } else {
        (0..nraw)
            .map(|index| {
                compare_one(
                    index,
                    b,
                    &center_snapshot,
                    center_reads,
                    errmat,
                    align,
                    greedy,
                )
            })
            .collect()
    };

    // Sequential apply, in raw-index order (order-sensitive — see this
    // function's doc).
    for (index, r) in results.into_iter().enumerate() {
        if r.aligned {
            b.nalign += 1;
        }
        if r.shrouded {
            b.nshroud += 1;
        }

        if index == center_raw_index {
            b.bis[i].self_lambda = r.lambda;
        }

        // Store the comparison iff it's potentially useful, exactly as the
        // reference's two-tier E_minmax gate does (see the module doc on
        // `Raw::e_minmax` in containers.rs for what each tier means).
        if r.lambda * b.total_reads as f64 > r.e_minmax_before {
            if r.lambda * center_reads as f64 > r.e_minmax_before {
                b.raws[index].e_minmax = r.lambda * center_reads as f64;
            }
            // hamming requires a real comparison; the reference dereferences
            // sub unconditionally here too, relying on the same invariant.
            let hamming = r
                .hamming
                .expect("comparison passed the E_minmax gate with no Sub — invariant violated");
            let comp = Comparison {
                bi: i,
                raw: index,
                lambda: r.lambda,
                hamming,
            };
            b.bis[i].comp.push(comp);
            if i == 0 || index == center_raw_index {
                b.raws[index].comp = Some(comp);
            }
        }
    }
}

/// Move each raw to whichever cluster currently gives it the highest expected
/// read count; a cluster's center can never leave. Returns whether anything
/// moved (`b_shuffle2`, `cluster.cpp:210`).
///
/// Iterates each cluster's raws **backwards** — required because moving a raw
/// uses `Vec::swap_remove` (matching the reference's manual swap-with-last),
/// which would otherwise skip an element.
pub fn b_shuffle2(b: &mut B) -> bool {
    let nraw = b.nraw();
    let nclust = b.nclust();
    let mut shuffled = false;

    // Comparisons to every raw exist in cluster 0, in raw-index order (the
    // very first b_compare call, with kdist_cutoff=1.0, screens nothing out).
    let mut best: Vec<Comparison> = b.bis[0].comp.clone();
    assert_eq!(
        best.len(),
        nraw,
        "cluster 0 must have exactly one comparison per raw"
    );
    let mut best_e: Vec<f64> = best
        .iter()
        .map(|c| c.lambda * b.bis[0].reads as f64)
        .collect();

    for i in 1..nclust {
        for comp in &b.bis[i].comp {
            let e = comp.lambda * b.bis[i].reads as f64;
            if e > best_e[comp.raw] {
                best[comp.raw] = *comp;
                best_e[comp.raw] = e;
            }
        }
    }

    for i in 0..nclust {
        let mut r = b.bis[i].nraw();
        while r > 0 {
            r -= 1;
            let raw_idx = b.bis[i].raws[r];
            let target = best[raw_idx].bi;
            if target != i {
                if raw_idx == b.bis[i].center_idx() {
                    continue; // the center can never leave its cluster
                }
                let popped_reads = b.raws[raw_idx].reads;
                let popped = crate::sequence::bi_pop_raw(&mut b.bis[i], r, popped_reads);
                debug_assert_eq!(popped, raw_idx);
                crate::sequence::bi_add_raw(&mut b.bis[target], raw_idx, popped_reads);
                b.raws[raw_idx].comp = Some(best[raw_idx]);
                shuffled = true;
            }
        }
    }

    shuffled
}

/// Find the most significant outlier raw (by abundance p-value, Bonferroni
/// corrected by `nraw`) and, if it clears `omegaA` (or `omegaP` for a raw with
/// prior evidence), bud it off into a brand new cluster. Returns the new
/// cluster's index, or `None` if nothing budded (`b_bud`, `cluster.cpp:274`).
pub fn b_bud(b: &mut B, min_fold: f64, min_hamming: u32, min_abund: u32) -> Option<usize> {
    let mut min_i: Option<usize> = None;
    let mut min_r: usize = 0;
    let mut min_p = b.raws[b.bis[0].center_idx()].p;
    let mut min_reads = b.raws[b.bis[0].center_idx()].reads;

    let mut min_i_prior: Option<usize> = None;
    let mut min_r_prior: usize = 0;
    let mut min_p_prior = b.raws[b.bis[0].center_idx()].p;
    let mut min_reads_prior = b.raws[b.bis[0].center_idx()].reads;

    for i in 0..b.nclust() {
        for r in 1..b.bis[i].nraw() {
            // r=0 is the center (see the module doc); never budded.
            let raw_idx = b.bis[i].raws[r];
            let raw_reads = b.raws[raw_idx].reads;
            if raw_reads < min_abund {
                continue;
            }
            let comp = b.raws[raw_idx].comp();
            let (hamming, lambda) = (comp.hamming, comp.lambda);

            if hamming >= min_hamming
                && (min_fold <= 1.0
                    || raw_reads as f64 >= min_fold * lambda * b.bis[i].reads as f64)
            {
                let raw_p = b.raws[raw_idx].p;
                if raw_p < min_p || (raw_p == min_p && raw_reads > min_reads) {
                    min_i = Some(i);
                    min_r = r;
                    min_p = raw_p;
                    min_reads = raw_reads;
                }
                if b.raws[raw_idx].prior
                    && (raw_p < min_p_prior
                        || (raw_p == min_p_prior && raw_reads > min_reads_prior))
                {
                    min_i_prior = Some(i);
                    min_r_prior = r;
                    min_p_prior = raw_p;
                    min_reads_prior = raw_reads;
                }
            }
        }
    }

    let p_a = min_p * b.nraw() as f64; // Bonferroni correction
    let p_p = min_p_prior;

    if p_a < b.omega_a && min_i.is_some() {
        let mini = min_i.unwrap();
        let comp = *b.raws[b.bis[mini].raws[min_r]].comp();
        let expected = comp.lambda * b.bis[mini].reads as f64;
        let raw_reads = b.raws[b.bis[mini].raws[min_r]].reads;

        let popped = crate::sequence::bi_pop_raw(&mut b.bis[mini], min_r, raw_reads);
        let new_i = new_bi(
            b,
            'A',
            Some(mini),
            p_a,
            raw_reads as f64 / expected,
            expected,
            Some(comp),
        );
        crate::sequence::bi_add_raw(&mut b.bis[new_i], popped, raw_reads);
        crate::sequence::bi_assign_center(&mut b.bis[new_i], &mut b.raws);
        return Some(new_i);
    } else if p_p < b.omega_p && min_i_prior.is_some() {
        let mini = min_i_prior.unwrap();
        let comp = *b.raws[b.bis[mini].raws[min_r_prior]].comp();
        let expected = comp.lambda * b.bis[mini].reads as f64;
        let raw_reads = b.raws[b.bis[mini].raws[min_r_prior]].reads;

        let popped = crate::sequence::bi_pop_raw(&mut b.bis[mini], min_r_prior, raw_reads);
        let new_i = new_bi(
            b,
            'P',
            None,
            p_p,
            raw_reads as f64 / expected,
            expected,
            Some(comp),
        );
        crate::sequence::bi_add_raw(&mut b.bis[new_i], popped, raw_reads);
        crate::sequence::bi_assign_center(&mut b.bis[new_i], &mut b.raws);
        return Some(new_i);
    }

    None
}

/// Append a brand new, empty `Bi` with the given birth metadata and return
/// its index (`bi_new` + `b_add_bi`, `containers.cpp:53`/`:166`).
fn new_bi(
    b: &mut B,
    birth_type: char,
    birth_from: Option<usize>,
    birth_pval: f64,
    birth_fold: f64,
    birth_e: f64,
    birth_comp: Option<Comparison>,
) -> usize {
    b.bis.push(Bi {
        raws: Vec::new(),
        reads: 0,
        self_lambda: 0.0,
        update_e: true,
        check_locks: true,
        comp: Vec::new(),
        birth_type,
        birth_from,
        birth_pval,
        birth_fold,
        birth_e,
        birth_comp,
    });
    b.bis.len() - 1
}

/* =========================================================================
The denoiser's top-level driver (Rmain.cpp: dada_uniques/run_dada, pval.cpp: b_p_update)
========================================================================= */

/// The subset of dada2's `dadaOpt`s this port implements (Phase 3 core;
/// `final_consensus`/`multithread`/`verbose`/`SSE` are reference parameters
/// with no effect here — `final_consensus` is unused even in the reference's
/// `run_dada` body, and the rest are execution-strategy/debugging knobs with
/// no bearing on the result).
#[derive(Clone, Copy, Debug)]
pub struct DadaOpts {
    pub align: AlignParams,
    pub omega_a: f64,
    pub omega_p: f64,
    pub omega_c: f64,
    pub detect_singletons: bool,
    /// `0` means "unlimited" (the reference substitutes `nraw`, `Rmain.cpp:314`).
    pub max_clust: usize,
    pub min_fold: f64,
    pub min_hamming: u32,
    pub min_abund: u32,
    pub use_quals: bool,
    pub greedy: bool,
}

/// Cap on `b_shuffle2` retries per bud (`MAX_SHUFFLE`, `dada.h:30`).
const MAX_SHUFFLE: u32 = 10;

/// Build the initial partition: one cluster holding every raw
/// (`b_new`/`b_init`, `containers.cpp:78`/`:111`).
pub fn b_new(raws: Vec<Raw>, omega_a: f64, omega_p: f64, use_quals: bool) -> B {
    let total_reads: u64 = raws.iter().map(|r| r.reads as u64).sum();
    let mut b = B {
        raws,
        bis: Vec::new(),
        total_reads,
        omega_a,
        omega_p,
        use_quals,
        nalign: 0,
        nshroud: 0,
    };
    b_init(&mut b);
    b
}

fn b_init(b: &mut B) {
    b.bis.clear();
    b.bis.push(Bi {
        raws: Vec::new(),
        reads: 0,
        self_lambda: 0.0,
        update_e: true,
        check_locks: true,
        comp: Vec::new(),
        birth_type: 'I',
        birth_from: None,
        birth_pval: 0.0,
        birth_fold: 1.0,
        birth_e: b.total_reads as f64,
        birth_comp: None,
    });
    for index in 0..b.nraw() {
        let reads = b.raws[index].reads;
        bi_add_raw(&mut b.bis[0], index, reads);
    }
    bi_census(&mut b.bis[0], &b.raws);
    bi_assign_center(&mut b.bis[0], &mut b.raws);
}

/// Recompute each cluster's raws' abundance p-values (only where membership
/// actually changed, via `update_e`), and — in greedy mode, only the first
/// time a cluster is touched (`check_locks`) — lock raws whose expected reads
/// from the center alone already exceed their observed reads
/// (`b_p_update`, `pval.cpp:14`).
pub fn b_p_update(b: &mut B, greedy: bool, detect_singletons: bool) {
    for i in 0..b.nclust() {
        if b.bis[i].update_e {
            let bi_reads = b.bis[i].reads as u32;
            for r in 0..b.bis[i].nraw() {
                let raw_idx = b.bis[i].raws[r];
                let comp = *b.raws[raw_idx].comp();
                let p = get_pa(
                    comp.lambda,
                    comp.hamming,
                    bi_reads,
                    b.raws[raw_idx].reads,
                    b.raws[raw_idx].prior,
                    detect_singletons,
                );
                b.raws[raw_idx].p = p;
            }
            b.bis[i].update_e = false;
        }

        if greedy && b.bis[i].check_locks {
            let center_idx = b.bis[i].center_idx();
            let center_reads = b.raws[center_idx].reads;
            for r in 0..b.bis[i].nraw() {
                let raw_idx = b.bis[i].raws[r];
                let lambda = b.raws[raw_idx].comp().lambda;
                let e_reads_center = center_reads as f64 * lambda;
                if e_reads_center > b.raws[raw_idx].reads as f64 {
                    b.raws[raw_idx].lock = true;
                }
                if raw_idx == center_idx {
                    b.raws[raw_idx].lock = true;
                }
            }
            b.bis[i].check_locks = false;
        }
    }
}

/// The greedy divisive clustering loop: align everything to the initial
/// cluster, then repeatedly bud off the most significant outlier and
/// reshuffle until nothing more clears `omegaA`/`omegaP` (`run_dada`,
/// `Rmain.cpp:297`).
///
/// Assumes `raws` already have kmer/kord vectors precomputed if
/// `opts.align.use_kmers` is set — that's the caller's job here just as it is
/// the reference's (`dada_uniques` precomputes them before calling
/// `run_dada`; see [`dada_uniques`]).
pub fn run_dada(raws: Vec<Raw>, errmat: &[Vec<f64>], opts: &DadaOpts) -> B {
    let mut b = b_new(raws, opts.omega_a, opts.omega_p, opts.use_quals);

    // The very first comparison is hardcoded to kdist_cutoff=1.0 (screens
    // nothing out) — load-bearing, not a default: it's what guarantees every
    // raw's E_minmax/comp get initialized before anything reads them, and
    // what guarantees cluster 0's comp vector has exactly one entry per raw
    // in raw-index order (see cluster.rs's b_shuffle2 doc).
    let mut initial_align = opts.align;
    initial_align.kdist_cutoff = 1.0;
    b_compare(&mut b, 0, errmat, &initial_align, opts.greedy);
    b_p_update(&mut b, opts.greedy, opts.detect_singletons);

    let max_clust = if opts.max_clust < 1 {
        b.nraw()
    } else {
        opts.max_clust
    };

    while b.nclust() < max_clust {
        let Some(newi) = b_bud(&mut b, opts.min_fold, opts.min_hamming, opts.min_abund) else {
            break;
        };
        b_compare(&mut b, newi, errmat, &opts.align, opts.greedy);

        let mut nshuffle = 0u32;
        loop {
            let shuffled = b_shuffle2(&mut b);
            nshuffle += 1;
            if !(shuffled && nshuffle < MAX_SHUFFLE) {
                break;
            }
        }
        b_p_update(&mut b, opts.greedy, opts.detect_singletons);
    }

    b
}

/// Final per-raw outcome: which cluster it belongs to, or `None` if it was
/// "corrected" into its cluster's center (mirrors R's `NA` in the `map`
/// output) — computed by the `omegaC` pass below.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RawOutcome {
    pub cluster: usize,
    pub corrected: bool,
    pub p: f64,
}

/// The `dada_uniques` post-processing pass (`Rmain.cpp:238-252`): centers get
/// `p=1`; every other raw gets a fresh p-value computed *unconditionally as
/// if it had prior evidence* (`calc_pA(..., prior=true)` — this is the
/// reference's own hardcoded `true`, not a simplification), and is marked
/// "corrected" (merged into its cluster's center) iff that p-value is below
/// `omegaC`.
pub fn finalize(b: &mut B, omega_c: f64) -> Vec<RawOutcome> {
    let mut outcomes = vec![
        RawOutcome {
            cluster: 0,
            corrected: true,
            p: 0.0
        };
        b.nraw()
    ];
    for i in 0..b.nclust() {
        let bi_reads = b.bis[i].reads as u32;
        let center_idx = b.bis[i].center_idx();
        for r in 0..b.bis[i].nraw() {
            let raw_idx = b.bis[i].raws[r];
            let (p, corrected) = if raw_idx == center_idx {
                (1.0, true)
            } else {
                let comp = *b.raws[raw_idx].comp();
                let e_reads = comp.lambda * bi_reads as f64;
                let p = calc_pa(b.raws[raw_idx].reads, e_reads, true);
                (p, p >= omega_c)
            };
            b.raws[raw_idx].p = p;
            b.raws[raw_idx].correct = corrected;
            outcomes[raw_idx] = RawOutcome {
                cluster: i,
                corrected,
                p,
            };
        }
    }
    outcomes
}

/// The real top-level entry point (`dada_uniques`, `Rmain.cpp:30`): precompute
/// kmers, run the clustering loop, apply the `omegaC` correction. Returns the
/// final partition plus each raw's outcome.
pub fn dada_uniques(
    mut raws: Vec<Raw>,
    errmat: &[Vec<f64>],
    opts: &DadaOpts,
) -> (B, Vec<RawOutcome>) {
    if opts.align.use_kmers {
        for raw in raws.iter_mut() {
            raw.compute_kmers(opts.align.gapless);
        }
    }
    let mut b = run_dada(raws, errmat, opts);
    let outcomes = finalize(&mut b, opts.omega_c);
    (b, outcomes)
}

/// The subset of the R-facing `clustering` data.frame ([`crate::dada::dada_uniques`]'s
/// caller, `dada.R`, actually consumes downstream (`mergePairs`' `sequence`/`n0`
/// columns): a cluster's representative sequence and its "perfect" read count
/// (`b_make_clustering_df`, `error.cpp:9`).
#[derive(Clone, Debug)]
pub struct ClusterSummary {
    /// The most-abundant raw's sequence, decoded to ACGT — **not** necessarily
    /// the cluster's center: the reference recomputes this from whichever raw
    /// currently has the most reads (`error.cpp:19-27`), which can differ from
    /// the center after later raws join via `b_shuffle2` (the center itself
    /// never changes after its cluster is created — see `cluster.rs`'s module
    /// doc — but a *more* abundant raw can still join later).
    pub sequence: Vec<u8>,
    /// Total reads among `correct=true` raws in this cluster.
    pub abundance: u32,
    /// Reads (among `correct=true` raws) with zero substitutions to the
    /// cluster's center — `mergePairs`' `prefer` uses this to pick which side
    /// "wins" a merge's overlap mismatches.
    pub n0: u32,
}

/// Summarize every cluster's representative sequence / abundance / `n0`
/// (`b_make_clustering_df`, `error.cpp:9`, restricted to the fields
/// `mergePairs` needs — n1/birth_*/pval/nraw are diagnostic-only and not
/// ported here).
///
/// **Known fidelity gap**: the reference recomputes each raw's substitution
/// count *fresh* for this output (`Rmain.cpp`'s `FinalSubsParallel`), forcing
/// `use_kmers=false` — which, because the gapless dispatch in `raw_align`
/// only activates when `use_kmers=true` (its ordered-kmer distance is never
/// computed otherwise), means that recompute **never** takes the
/// `nwalign_gapless` path even when the main clustering run had
/// `gapless=true`. This port instead reuses `Raw::comp` as tracked during
/// clustering, which *can* have gone through `nwalign_gapless`. The two only
/// disagree when a raw's alignment to its center actually took the gapless
/// shortcut (ordered-kmer distance equal to count-kmer distance) — a real,
/// currently-unclosed fidelity gap, not an oversight to be silently ignored.
pub fn clustering_summary(b: &B) -> Vec<ClusterSummary> {
    let mut out = Vec::with_capacity(b.nclust());
    for i in 0..b.nclust() {
        let mut max_reads = 0u32;
        let mut max_raw_idx: Option<usize> = None;
        let mut abundance = 0u32;
        let mut n0 = 0u32;
        for &raw_idx in &b.bis[i].raws {
            let raw = &b.raws[raw_idx];
            if raw.reads > max_reads {
                max_reads = raw.reads;
                max_raw_idx = Some(raw_idx);
            }
            if raw.correct {
                abundance += raw.reads;
                if raw.comp().hamming == 0 {
                    n0 += raw.reads;
                }
            }
        }
        let sequence = max_raw_idx
            .map(|idx| crate::sequence::int2nt(&b.raws[idx].seq))
            .unwrap_or_default();
        out.push(ClusterSummary {
            sequence,
            abundance,
            n0,
        });
    }
    out
}

/// Observed-transition-by-quality-score matrix, matching
/// `b_make_transition_by_quality_matrix` (`error.cpp:131`) — the raw input to
/// `loessErrfun`'s error-rate estimation ([`crate::errormodel::loess_errfun`]).
///
/// For every `correct` raw, re-aligns it against its cluster's center
/// (`sub_new`, reusing the same Phase 1/3-validated alignment machinery) and
/// walks every non-gap aligned position, incrementing `trans[4*nti0+nti1][q]`
/// by the raw's abundance — including *matching* positions (`nti0==nti1`),
/// which is what makes `trans`'s diagonal entries (and hence `loessErrfun`'s
/// `tot = colSums(trans[nti->*])`) meaningful. Assumes every raw is pure ACGT
/// (`nti0`/`nti1` always `0..=3`) — the reference's own precondition,
/// enforced upstream by `dada()`'s `C_isACGT` check (`pipeline.rs`) before
/// any raw ever reaches clustering.
///
/// `ncol` is the quality-score range to tally into (`0..ncol`, i.e. the
/// current error matrix's column count) — must cover every quality score
/// actually present in these raws, which holds automatically when `ncol`
/// matches the error matrix that produced this clustering result (qualities
/// are validated against it up front by `extend_error_matrix`). Pass `1` and
/// rely on `raw.qual == None` when `use_quals` is off, matching the
/// reference's `has_quals=false -> ncol=1` collapse.
///
/// **Known fidelity gap, same root cause as [`clustering_summary`]'s `n0`**:
/// the reference recomputes this alignment via `Rmain.cpp`'s
/// `FinalSubsParallel`, which forces `use_kmers=false` and so can never take
/// the `nwalign_gapless` shortcut even when the main run used
/// `gapless=true`; this port instead re-aligns using the same `opts.align`
/// as the main clustering run, so it can diverge specifically when a raw's
/// alignment would take the gapless shortcut in one recompute but not the
/// other — the identical, already-documented divergence condition, just
/// affecting the learned error rates instead of a single cluster's `n0`.
pub fn transition_matrix(b: &B, opts: &DadaOpts, ncol: usize) -> Vec<Vec<f64>> {
    let mut trans = vec![vec![0.0f64; ncol]; 16];
    for bi in &b.bis {
        let center = &b.raws[bi.raws[0]];
        for &raw_idx in &bi.raws {
            let raw = &b.raws[raw_idx];
            if !raw.correct {
                continue;
            }
            let sub = match sub_new(center, raw, &opts.align) {
                Some(s) => s,
                None => continue,
            };
            for pos0 in 0..center.length() {
                let pos1 = sub.map[pos0];
                if pos1 == GAP_GLYPH {
                    continue;
                }
                let pos1 = pos1 as usize;
                let nti0 = (center.seq[pos0] - 1) as usize;
                let nti1 = (raw.seq[pos1] - 1) as usize;
                let q = raw.qual.as_ref().map(|q| q[pos1] as usize).unwrap_or(0);
                trans[4 * nti0 + nti1][q] += raw.reads as f64;
            }
        }
    }
    trans
}
