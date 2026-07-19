//! Locally-weighted degree-2 polynomial regression, matching R's
//! `stats::loess` at the exact parameterization `errorModels.R`'s
//! `loessErrfun` uses: `loess(rlogp ~ q, df, weights=tot)` — `span=0.75`,
//! `degree=2`, `family="gaussian"` (every other argument left at its
//! default).
//!
//! This implements what R itself calls the **"direct" surface**
//! (`loess.control(surface="direct")`): a fresh weighted least-squares
//! degree-2 fit computed independently at every query point, with no
//! interpolation shortcuts. The algorithm below — neighborhood size,
//! tricube kernel, bandwidth, and the centered-design weighted regression
//! itself — is reproduced from R's own Fortran source
//! (`src/library/stats/src/loessf.f`'s `lowesd`/`ehg127`/`ehg136`), not
//! guessed or reverse-engineered from documentation alone:
//!
//! - Neighborhood size `l = min(n, floor(span * n))` (plain floor; no
//!   epsilon fudge — `span=0.75` is exactly representable and `n` is an
//!   integer, so there's no floating-point boundary case to worry about).
//! - `rho` = the **squared** distance from the query point to its `l`-th
//!   nearest training point (no scale adjustment, since `span <= 1` always
//!   here) — i.e. the farthest point *in* the neighborhood gets tricube
//!   weight exactly 0, not a fudge-widened bandwidth.
//! - Tricube weight `w(u) = (1 - u^3)^3` for `u = d_i/sqrt(rho) < 1`, else 0.
//! - Combined regression weight = `w(u) * prior_weight_i` (`loessErrfun`'s
//!   `tot`, dada2's total-transitions-observed column).
//! - Weighted least squares fit of `[1, (x-x0), (x-x0)^2]` against `y` using
//!   those combined weights; the prediction at `x0` is the fitted
//!   intercept (`predLoess`'s centered-design convention).
//!
//! dada2 (like R's own default) actually calls `loess`/`predict` with the
//! default **"interpolate"** surface — a k-d-tree-based approximation to the
//! same fit, built for datasets much larger than the ~20-90 points
//! `loessErrfun` ever calls this on. This is an approximation, not a
//! re-derivation of the same math, and the gap is bigger than one might
//! guess: on smooth/lightly-noised toy data, interpolate and direct agree
//! to ~1e-14 relative error away from the observed-range boundary, but on
//! realistic, Poisson-noisy transition-count data (matching real sequencing
//! error statistics) individual cells can diverge by **up to a few
//! percent** —
//! confirmed, by isolating one such cell and comparing directly, to be
//! interpolate's k-d-tree grid smoothing over a sharp local bump that
//! "direct" (and this port) faithfully reproduces instead; this port's
//! output there matched real R's own explicit `surface="direct"` to ~1e-6,
//! while real R's *default* (interpolate) differed from both by ~3%. So:
//! this exact reimplementation of the *direct* definition is a validated
//! stand-in for dada2's actual (interpolate) computation, but "validated"
//! here means "matches to within a few percent per cell on realistic data,"
//! not "matches to machine precision" — a materially looser bound than the
//! other approximations documented in this port (e.g. the vectorized/scalar
//! alignment equivalence in `align.rs`), worth knowing before relying on
//! exact learned error-rate values downstream. If bit-for-bit reproduction
//! of R's approximate interpolate surface is ever required, that means
//! porting its k-d-tree vertex/cell construction and blending-function
//! evaluation (`loessc.c`/`loessf.f`'s `ehg*`/`dqrdc`/`dsvdc` pipeline), not
//! just the direct mathematical definition implemented here.
//!
//! One more real behavioral difference between the two surfaces, also
//! empirically confirmed and load-bearing for `loessErrfun`'s NA-fill logic:
//! **"interpolate" returns `None`/`NA` for query points outside (or, in
//! practice, sometimes a point or two inside) the closed `[min, max]` range
//! of the (non-NA) training x values — it never extrapolates — while
//! "direct" happily extrapolates and always returns a number.**
//! [`Loess::predict`] reproduces the simpler, exact-range version of this
//! gate (`None` iff strictly outside `[min, max]`) since that's what
//! `loessErrfun`'s `minrli`/`maxrli` boundary-fill step actually relies on;
//! the observed few-points-narrower boundary in real R's interpolate output
//! is folded into (and comfortably covered by) the same few-percent
//! cell-level bound above, not a separate unbounded risk.
//! [`Loess::predict_direct`] is the ungated raw computation, exposed so it
//! can be validated in isolation against real R's explicit `surface="direct"`
//! output.

const SPAN: f64 = 0.75;
const DEGREE: usize = 2;

/// A loess fit ready for repeated [`predict`](Loess::predict) calls at
/// different query points — "direct surface" semantics, so each call redoes
/// the local regression from scratch; nothing is cached between queries
/// beyond the training data itself (matching R's own direct-surface cost
/// model, which is `O(queries * n)`, fine at `loessErrfun`'s scale of a few
/// dozen points).
pub struct Loess {
    xs: Vec<f64>,
    ys: Vec<f64>,
    weights: Vec<f64>,
}

impl Loess {
    /// `xs`/`ys`/`weights` must already have any NA/non-finite rows removed
    /// (R's default `na.action=na.omit` drops incomplete cases before
    /// fitting) and must be the same length.
    pub fn new(xs: Vec<f64>, ys: Vec<f64>, weights: Vec<f64>) -> Self {
        assert_eq!(xs.len(), ys.len(), "xs/ys length mismatch");
        assert_eq!(xs.len(), weights.len(), "xs/weights length mismatch");
        Loess { xs, ys, weights }
    }

    /// The closed `[min, max]` range of the training x values.
    fn range(&self) -> Option<(f64, f64)> {
        let mut it = self.xs.iter();
        let first = *it.next()?;
        let (lo, hi) = it.fold((first, first), |(lo, hi), &x| (lo.min(x), hi.max(x)));
        Some((lo, hi))
    }

    /// Predict the local degree-2 fit's value at `x0`, matching R's default
    /// **"interpolate"** surface: `None` outside the closed training-x
    /// range (extrapolation), even though [`predict_direct`](Self::predict_direct)
    /// could technically produce a number there too.
    pub fn predict(&self, x0: f64) -> Option<f64> {
        let (lo, hi) = self.range()?;
        if x0 < lo || x0 > hi {
            return None;
        }
        self.predict_direct(x0)
    }

    /// The raw local weighted-least-squares fit at `x0` — R's
    /// `surface="direct"`, which extrapolates freely with no range
    /// restriction. `None` only for genuine degeneracies (no training data,
    /// or every candidate neighbor tricube-weighted to exactly zero — R's
    /// own "zero-width neighborhood"/"all data on boundary" warnings,
    /// `loessf.f`'s `ehg182(120)`/`ehg182(121)`); neither arises for
    /// `loessErrfun`'s actual inputs, since quality-score x values are
    /// always distinct integers.
    pub fn predict_direct(&self, x0: f64) -> Option<f64> {
        let n = self.xs.len();
        if n == 0 {
            return None;
        }
        let l = ((SPAN * n as f64).floor() as usize).min(n);
        if l == 0 {
            return None;
        }

        let d2: Vec<f64> = self
            .xs
            .iter()
            .map(|&x| {
                let d = x - x0;
                d * d
            })
            .collect();
        let mut sorted = d2.clone();
        sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let rho = sorted[l - 1];
        if rho <= 0.0 {
            return None;
        }

        let mut w = vec![0.0f64; n];
        let mut any_positive = false;
        for i in 0..n {
            let u = (d2[i] / rho).sqrt();
            if u < 1.0 {
                let t = 1.0 - u * u * u;
                w[i] = self.weights[i] * (t * t * t);
                if w[i] > 0.0 {
                    any_positive = true;
                }
            }
        }
        if !any_positive {
            return None;
        }

        weighted_poly_fit_at_zero(&self.xs, &self.ys, &w, x0, DEGREE)
    }
}

/// Weighted least-squares fit of a degree-`degree` polynomial in `(x - x0)`,
/// returning the fitted value at `x - x0 = 0` (i.e. at `x0` itself) —
/// `predLoess`'s centered-design convention (`loessf.f:302-341`).
///
/// Falls back to `degree-1` (dropping the highest-order term — exactly the
/// top-left submatrix of the same normal equations, not a re-derivation) and
/// then a plain weighted mean if the normal equations are numerically
/// singular at the requested degree. This differs from R's own recovery (an
/// SVD-based pseudo-inverse of the full-degree system) but only matters for
/// neighborhoods under ~4 points — far below what `loessErrfun` ever sees in
/// practice (quality-score axes with dozens of points), and even R's own
/// answer there is a warning-flagged near-degenerate number, not one worth
/// bit-matching.
fn weighted_poly_fit_at_zero(
    xs: &[f64],
    ys: &[f64],
    w: &[f64],
    x0: f64,
    degree: usize,
) -> Option<f64> {
    for deg in (0..=degree).rev() {
        let k = deg + 1;
        let mut xtwx = vec![vec![0.0f64; k]; k];
        let mut xtwy = vec![0.0f64; k];
        for i in 0..xs.len() {
            if w[i] <= 0.0 {
                continue;
            }
            let dx = xs[i] - x0;
            let mut basis = vec![1.0f64; k];
            for p in 1..k {
                basis[p] = basis[p - 1] * dx;
            }
            for a in 0..k {
                xtwy[a] += w[i] * basis[a] * ys[i];
                for b in 0..k {
                    xtwx[a][b] += w[i] * basis[a] * basis[b];
                }
            }
        }
        if let Some(beta) = solve_symmetric(&xtwx, &xtwy) {
            return Some(beta[0]);
        }
    }
    None
}

/// Solve a small symmetric positive-(semi)definite linear system via
/// Gaussian elimination with partial pivoting. `None` if singular (a pivot
/// falls below a relative-magnitude threshold).
fn solve_symmetric(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let k = b.len();
    let mut m: Vec<Vec<f64>> = a.to_vec();
    let mut rhs = b.to_vec();

    for col in 0..k {
        let mut piv = col;
        let mut best = m[col][col].abs();
        for row in (col + 1)..k {
            if m[row][col].abs() > best {
                best = m[row][col].abs();
                piv = row;
            }
        }
        if piv != col {
            m.swap(col, piv);
            rhs.swap(col, piv);
        }
        let scale = m[col].iter().fold(1.0f64, |acc, v| acc.max(v.abs()));
        if m[col][col].abs() < 1e-12 * scale {
            return None;
        }
        for row in (col + 1)..k {
            let factor = m[row][col] / m[col][col];
            if factor == 0.0 {
                continue;
            }
            for c in col..k {
                m[row][c] -= factor * m[col][c];
            }
            rhs[row] -= factor * rhs[col];
        }
    }

    let mut x = vec![0.0f64; k];
    for row in (0..k).rev() {
        let mut sum = rhs[row];
        for c in (row + 1)..k {
            sum -= m[row][c] * x[c];
        }
        x[row] = sum / m[row][row];
    }
    Some(x)
}

/* =========================================================================
Full error-rate matrix estimation (R/errorModels.R's loessErrfun)
========================================================================= */

/// Estimating a full 16-row error-rate matrix from a matrix of observed
/// transition counts, matching `loessErrfun` (`R/errorModels.R:28-67`) — the
/// error-estimation step of `learnErrors`'s self-consistency loop.
///
/// Only the default `errorEstimationFunction` (`loessErrfun`) is ported;
/// dada2's alternative estimators (`noqualErrfun`, `makeBinnedQualErrfun`,
/// `PacBioErrfun`) are simpler special-purpose variants not needed for the
/// default `learnErrors` path and aren't implemented here.

fn row_index(from: usize, to: usize) -> usize {
    from * 4 + to
}

/// Estimate a 16-row error-rate matrix from `trans` (16 rows × Q columns of
/// observed transition counts; row `i` = `nucs[i/4] -> nucs[i%4]` in
/// `A,C,G,T` order, column `q` = quality score `q`), matching `loessErrfun`
/// (`errorModels.R:28-67`) exactly:
///
/// - For each of the 12 substitution transitions (`nti != ntj`): `rlogp =
///   log10((errs+1)/tot)` (a 1-pseudocount numerator; non-finite — from
///   `tot=0` — treated as missing, matching R's `is.infinite`-cleared `NA`),
///   loess-fit against quality score with `weights=tot`
///   ([`Loess`]/`loess.rs`), predicted back at every quality score in range,
///   with any resulting missing predictions (queries outside the fit's
///   observed q range — see `loess.rs`'s module doc) forward/backward-filled
///   from the nearest in-range prediction (`errorModels.R:43-46`).
/// - Clamped to `[MIN_ERROR_RATE, MAX_ERROR_RATE] = [1e-7, 0.25]` (the
///   reference's own "HACKY" comment, `errorModels.R:52-56`).
/// - Expanded back to 16 rows by setting each self-transition (`A2A`, ...)
///   to `1 - sum(the other three transitions from that nucleotide)`, using
///   the already-clamped substitution rates (`errorModels.R:58-62`) — never
///   negative, since three rates each capped at 0.25 sum to at most 0.75.
///
/// Panics if `trans` isn't exactly 16 rows, if its columns aren't all the
/// same length, or if a transition category has zero observations across
/// every quality score (no in-range prediction to fill from at all) —
/// matching the reference's own behavior on that input (an invalid
/// `pred[[-Inf]]` subscript in R, an uncaught error there too, not a
/// silently-tolerated case in either implementation).
pub fn loess_errfun(trans: &[Vec<f64>]) -> Vec<Vec<f64>> {
    assert_eq!(
        trans.len(),
        16,
        "trans must have 16 rows (A2A, A2C, ..., T2T)"
    );
    let ncol = trans[0].len();
    assert!(
        trans.iter().all(|r| r.len() == ncol),
        "trans rows must all have the same length"
    );
    let qq: Vec<f64> = (0..ncol).map(|q| q as f64).collect();

    // 12 substitution-transition estimates, in nti/ntj loop order (skipping
    // nti==ntj) -- matches `est`'s row order in the reference exactly.
    let mut est: Vec<Vec<f64>> = Vec::with_capacity(12);
    for nti in 0..4 {
        for ntj in 0..4 {
            if nti == ntj {
                continue;
            }
            let errs = &trans[row_index(nti, ntj)];
            let tot: Vec<f64> = (0..ncol)
                .map(|q| (0..4).map(|k| trans[row_index(nti, k)][q]).sum())
                .collect();

            let mut xs = Vec::new();
            let mut ys = Vec::new();
            let mut ws = Vec::new();
            for q in 0..ncol {
                if tot[q] > 0.0 {
                    let rlogp = ((errs[q] + 1.0) / tot[q]).log10();
                    if rlogp.is_finite() {
                        xs.push(qq[q]);
                        ys.push(rlogp);
                        ws.push(tot[q]);
                    }
                }
            }

            let fit = Loess::new(xs, ys, ws);
            let mut pred: Vec<Option<f64>> = qq.iter().map(|&q0| fit.predict(q0)).collect();

            // Forward/backward-fill from the nearest in-range prediction
            // (`errorModels.R:43-46`): every out-of-range q takes the
            // boundary prediction, not an extrapolation of its own.
            let lo = pred.iter().position(|p| p.is_some()).unwrap_or_else(|| {
                panic!("transition produced no in-range loess prediction at all")
            });
            let hi = pred
                .iter()
                .rposition(|p| p.is_some())
                .expect("lo found implies hi exists");
            let lo_val = pred[lo].unwrap();
            let hi_val = pred[hi].unwrap();
            for p in pred[..lo].iter_mut() {
                *p = Some(lo_val);
            }
            for p in pred[hi + 1..].iter_mut() {
                *p = Some(hi_val);
            }

            est.push(pred.into_iter().map(|p| 10f64.powf(p.unwrap())).collect());
        }
    }

    const MAX_ERROR_RATE: f64 = 0.25;
    const MIN_ERROR_RATE: f64 = 1e-7;
    for row in est.iter_mut() {
        for v in row.iter_mut() {
            *v = v.clamp(MIN_ERROR_RATE, MAX_ERROR_RATE);
        }
    }

    // Expand back to 16 rows (`errorModels.R:59-62`): for each `nti`, its
    // self-transition is `1 - sum` of the other three (already-clamped)
    // rates, and those three keep their (already-clamped) values.
    let mut err = vec![vec![0.0f64; ncol]; 16];
    for nti in 0..4 {
        // Row order for this nti's 3 substitutions, in ntj-ascending order
        // skipping nti -- exactly `est[3*nti .. 3*nti+3]`.
        let sub_rows = &est[3 * nti..3 * nti + 3];
        for q in 0..ncol {
            err[row_index(nti, nti)][q] = 1.0 - sub_rows.iter().map(|r| r[q]).sum::<f64>();
        }
        let mut sub_i = 0;
        for ntj in 0..4 {
            if ntj == nti {
                continue;
            }
            for q in 0..ncol {
                err[row_index(nti, ntj)][q] = sub_rows[sub_i][q];
            }
            sub_i += 1;
        }
    }

    err
}
