//! The R-level `dada()` driver (`dada.R:144`), wiring a dereplicated sample
//! through to the clustering engine ([`crate::dada::dada_uniques`], Phase 3).
//!
//! [`dada`] covers the single-sample, fixed-error-matrix, non-`selfConsist`,
//! non-`pool` path — the common case when a pre-learned error matrix is
//! already available (dada2 itself bundles one as example data, `tperr1`).
//! [`learn_errors`] covers `learnErrors`'s self-consistency loop (`dada.R`'s
//! `selfConsist=TRUE` repeat loop, `errorModels.R:333-363`), including its
//! real multi-sample pooling (each round processes every sample, then sums
//! their transition counts before re-fitting the error matrix,
//! `accumulateTrans`) — pseudo-pooling (`pool="pseudo"`) isn't implemented
//! (see [`learn_errors`]'s doc).
//!
//! Named `pipeline.rs` rather than `dada.rs` (already taken by the Phase-3
//! module mirroring `Rmain.cpp`'s `dada_uniques`) since this mirrors a
//! different reference file: `dada.R`'s `dada()`.

use crate::dada::{dada_uniques, transition_matrix, DadaOpts, RawOutcome};
use crate::errormodel::loess_errfun;
use crate::io::Derep;
use crate::sequence::{nt2int, Raw};
use rayon::prelude::*;

/// Extend an error matrix's columns by repeating its last column, matching
/// `dada.R`'s own extension for reads with higher quality scores than the
/// provided matrix covers (`dada.R:283-296`). A no-op if `err` already has at
/// least `target_cols` columns.
///
/// Verified against real R running the reference logic verbatim (no C++
/// counterpart exists to check this through the no-R harness).
pub fn extend_error_matrix(err: &[Vec<f64>], target_cols: usize) -> Vec<Vec<f64>> {
    let mut out = err.to_vec();
    let cur_cols = out[0].len();
    if target_cols > cur_cols {
        for row in out.iter_mut() {
            let last = *row.last().expect("error matrix rows must be non-empty");
            row.extend(std::iter::repeat(last).take(target_cols - cur_cols));
        }
    }
    out
}

/// Validate an error matrix has the reference's required shape: 16 rows,
/// every entry in `[0, 1]` (`getErrors(..., enforce=TRUE)`, `errorModels.R:409-415`).
pub fn validate_error_matrix(err: &[Vec<f64>]) {
    assert_eq!(
        err.len(),
        16,
        "Error matrix must have 16 rows (A2A, A2C, ...)."
    );
    for row in err {
        for &v in row {
            assert!(
                (0.0..=1.0).contains(&v),
                "All error matrix entries must be in [0,1]."
            );
        }
    }
}

/// Run `dada()` on a single dereplicated sample against a fixed error matrix
/// (the non-`selfConsist` path, `dada.R:144`).
///
/// `priors` are prior sequences (exact matches against `derep.uniques`, ACGT
/// internal-encoded) to treat as `Raw::prior = true` — mirrors `dada()`'s
/// `names(drpi$uniques) %in% c(priors, pseudo_priors)` (pseudo-priors need
/// pooling, not implemented yet).
///
/// Panics if any unique sequence contains a non-ACGT byte (`C_isACGT`
/// validation, `dada.R:266-268`) — dada2's denoiser requires clean ACGT input;
/// upstream filtering (`maxN=0`, dada2's default) is expected to have already
/// excluded ambiguous bases.
pub fn dada(
    derep: &Derep,
    err: &[Vec<f64>],
    opts: &DadaOpts,
    priors: &[Vec<u8>],
) -> (crate::sequence::B, Vec<RawOutcome>) {
    validate_error_matrix(err);

    for u in &derep.uniques {
        assert!(
            u.seq
                .iter()
                .all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T')),
            "Invalid derep uniques: sequences must be made up only of A/C/G/T."
        );
    }

    let qmax = derep
        .uniques
        .iter()
        .flat_map(|u| u.quals.iter())
        .fold(0.0f64, |a, &b| a.max(b))
        .ceil() as usize;
    let err_extended = extend_error_matrix(err, qmax + 1);

    let raws: Vec<Raw> = derep
        .uniques
        .iter()
        .enumerate()
        .map(|(i, u)| {
            let is_prior = priors.iter().any(|p| p == &u.seq);
            Raw::new(
                nt2int(&u.seq),
                Some(u.quals.clone()),
                u.abundance,
                is_prior,
                i,
            )
        })
        .collect();

    dada_uniques(raws, &err_extended, opts)
}

/// The 16-row indices of the four self-transitions (`A2A`, `C2C`, `G2G`,
/// `T2T`), forced to `1.0` after the bootstrap round — see [`learn_errors`].
const SELF_TRANSITION_ROWS: [usize; 4] = [0, 5, 10, 15];

/// `learnErrors`' outcome for one sample (`errorModels.R:312-315`'s
/// `$err_out`/`$trans`, plus how many rounds the loop actually ran).
#[derive(Clone, Debug)]
pub struct LearnErrorsResult {
    /// The final learned 16-row error-rate matrix.
    pub err_out: Vec<Vec<f64>>,
    /// The observed transition-by-quality-score counts from the round that
    /// produced `err_out` (`$trans`).
    pub trans: Vec<Vec<f64>>,
    /// How many rounds past the bootstrap the loop ran before stopping.
    pub n_rounds: usize,
    /// Whether the loop stopped because `err_out` exactly repeated an
    /// earlier round's error matrix (`true`), or because `max_consist` was
    /// reached first (`false`) — the reference's own distinction
    /// (`errorModels.R:407-412`'s "Convergence after N rounds" vs.
    /// "Self-consistency loop terminated before convergence").
    pub converged: bool,
}

/// Sum several samples' transition-count matrices, zero-padding narrower
/// ones up to the widest before adding, matching `accumulateTrans`
/// (`dada.R:462-471`) — each sample's own matrix can be a different width
/// (bounded by that sample's own observed quality scores).
pub fn accumulate_trans(trans: &[Vec<Vec<f64>>]) -> Vec<Vec<f64>> {
    let maxcol = trans.iter().map(|t| t[0].len()).max().unwrap_or(0);
    let mut acc = vec![vec![0.0f64; maxcol]; 16];
    for t in trans {
        for row in 0..16 {
            for (col, &v) in t[row].iter().enumerate() {
                acc[row][col] += v;
            }
        }
    }
    acc
}

/// Learn an error-rate matrix from one or more dereplicated samples by
/// alternating sample inference ([`crate::dada::dada_uniques`]) and error
/// rate estimation ([`crate::errormodel::loess_errfun`]) until convergence —
/// `learnErrors`'s self-consistency loop for the `selfConsist=TRUE`,
/// `err=NULL` (bootstrap-initialized) case (`errorModels.R:333-363`,
/// `dada.R:250-404`'s `repeat` loop), including its real multi-sample
/// pooling: every round processes *every* sample in `dereps` (each against
/// its own, independently-sized error matrix — see below), then sums their
/// transition counts ([`accumulate_trans`]) before re-fitting a single
/// shared error matrix for the next round. A single-sample call is just a
/// one-element slice.
///
/// Pseudo-pooling (`pool="pseudo"`, which additionally derives cross-sample
/// prior sequences via `makeSequenceTable`) isn't implemented — this covers
/// `learnErrors`' own default (unpooled-priors, but still multi-sample)
/// behavior.
///
/// Every transition and quality validated `USE_QUALS=TRUE` (dada2's
/// default) throughout — `noqualErrfun`'s `USE_QUALS=FALSE` variant isn't
/// implemented (see `errmat.rs`'s module doc).
///
/// The bootstrap round (matching `dada.R:296-298`/`:385-388`): every sample
/// starts from its *own* all-`1.0` error matrix (every transition
/// "unsurprising", sized to `max(41, that sample's own qmax+1)` — the
/// reference computes this fresh per sample during the bootstrap round, not
/// from a shared width) with clustering forced to a single cluster
/// (`MAX_CLUST=1`, so nothing buds regardless of how surprising a variant
/// looks); their tallied naive transition counts are summed
/// ([`accumulate_trans`]) and fit into an initial shared error matrix —
/// then that matrix's four self-transition rows are forced to exactly
/// `1.0` (the reference's own `err[c(1,6,11,16),] <- 1.0`), so the very
/// next round's real clustering pass treats *any* mismatch as maximally
/// surprising and so infers as many distinct clusters as the data can
/// support. From round 1 onward every sample instead extends the *shared*
/// matrix from the previous round only as far as its own qmax requires
/// (`extend_error_matrix`) — since the shared matrix's width after the
/// bootstrap round already covers every sample's qmax (it was sized from
/// the accumulated, hence widest, transition matrix), this is a no-op in
/// practice past round 0.
///
/// Convergence matches the reference's own check: the loop stops once the
/// newly-fit error matrix is bit-for-bit identical to *any* previously-used
/// one (not just the immediately preceding round — a real cycle, not just
/// simple convergence, terminates it too), or once `max_consist` rounds
/// (dada2's own default is `10`) have run, whichever comes first.
pub fn learn_errors(dereps: &[Derep], opts: &DadaOpts, max_consist: usize) -> LearnErrorsResult {
    for derep in dereps {
        for u in &derep.uniques {
            assert!(
                u.seq
                    .iter()
                    .all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T')),
                "Invalid derep uniques: sequences must be made up only of A/C/G/T."
            );
        }
    }

    let sample_qmax: Vec<usize> = dereps
        .iter()
        .map(|derep| {
            derep
                .uniques
                .iter()
                .flat_map(|u| u.quals.iter())
                .fold(0.0f64, |a, &b| a.max(b))
                .ceil() as usize
        })
        .collect();

    let pristine_raws: Vec<Vec<Raw>> = dereps
        .iter()
        .map(|derep| {
            derep
                .uniques
                .iter()
                .enumerate()
                .map(|(i, u)| {
                    Raw::new(nt2int(&u.seq), Some(u.quals.clone()), u.abundance, false, i)
                })
                .collect()
        })
        .collect();

    let mut err: Vec<Vec<f64>> = Vec::new();
    let mut initialize_err = true;
    let mut history: Vec<Vec<Vec<f64>>> = Vec::new();
    let mut nconsist = 0usize;

    // Size-aware scheduling: dispatch samples to rayon in *descending*
    // unique-sequence count rather than input order. Real multi-sample
    // datasets can have order-of-magnitude size differences between samples;
    // with rayon's work-stealing splitter, whichever samples land first in the
    // iteration are the ones claimed while every worker is still free, so
    // starting with the biggest (slowest) samples avoids one of them being
    // claimed late as a straggler that leaves other workers idle waiting on
    // it alone -- the classic "longest processing time first" scheduling
    // heuristic. Each sample's cost here is exactly its own unique-sequence
    // count (known upfront), and is the same every round since
    // `pristine_raws` never changes size,
    // so it's computed once, outside the loop.
    let mut order: Vec<usize> = (0..pristine_raws.len()).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(pristine_raws[i].len()));

    loop {
        if nconsist > 0 {
            history.push(err.clone());
        }

        let mut iter_opts = *opts;
        if initialize_err {
            iter_opts.max_clust = 1;
        }

        // Every sample's inference this round reads only shared, not-yet-updated
        // state (`err`, `sample_qmax`, `iter_opts`) — `err` itself is only
        // ever written *after* this whole loop finishes (`new_err = ...`
        // below) — so, like `cluster::b_compare`'s per-raw parallelization,
        // this is a safe parallel-map over samples followed by a sequential
        // reduce (`accumulate_trans`). This is the dominant cost in
        // `learn_errors` (called once per round, up to `max_consist` times,
        // vs. the final per-sample `dada_uniques` pass which runs just once).
        //
        // Dispatched in `order` (biggest sample first, see above) rather
        // than plain input order, then re-sorted back to original index
        // before `accumulate_trans` runs: this only changes *when* each
        // sample's work starts, never the summation order `accumulate_trans`
        // folds over, so the result stays bit-for-bit identical to the
        // pre-scheduling-change output.
        let mut indexed: Vec<(usize, Vec<Vec<f64>>)> = order
            .par_iter()
            .map(|&i| {
                let raws = &pristine_raws[i];
                let erri = if initialize_err {
                    let ncol = (sample_qmax[i] + 1).max(41);
                    vec![vec![1.0; ncol]; 16]
                } else {
                    extend_error_matrix(&err, sample_qmax[i] + 1)
                };
                let (b, _outcomes) = dada_uniques(raws.clone(), &erri, &iter_opts);
                (i, transition_matrix(&b, &iter_opts, erri[0].len()))
            })
            .collect();
        indexed.sort_by_key(|(i, _)| *i);
        let trans_per_sample: Vec<Vec<Vec<f64>>> = indexed.into_iter().map(|(_, t)| t).collect();
        let trans = accumulate_trans(&trans_per_sample);

        let mut new_err = loess_errfun(&trans);
        if initialize_err {
            initialize_err = false;
            for &self_row in &SELF_TRANSITION_ROWS {
                for v in new_err[self_row].iter_mut() {
                    *v = 1.0;
                }
            }
        }

        let converged = history.iter().any(|h| h == &new_err);
        err = new_err;

        if converged || nconsist >= max_consist {
            return LearnErrorsResult {
                err_out: err,
                trans,
                n_rounds: nconsist,
                converged,
            };
        }
        nconsist += 1;
    }
}
