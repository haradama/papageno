//! Direct edge-case checks for `errormodel.rs`'s `Loess::predict_direct` --
//! deliberately degenerate synthetic (x, y, weight) training sets, exercising
//! every one of its documented "genuine degeneracy" `None` returns plus the
//! degree-fallback path in `weighted_poly_fit_at_zero`/`solve_symmetric`. No
//! sequences or FASTQ involved -- pure numerical edge cases.

use papageno_core::errormodel::Loess;

#[test]
fn predict_direct_on_no_training_points_is_none() {
    let loess = Loess::new(vec![], vec![], vec![]);
    assert_eq!(loess.predict_direct(0.0), None);
}

#[test]
fn predict_direct_on_a_single_training_point_is_none() {
    // `l = floor(span * n).min(n)` is 0 for `n=1` (`floor(0.75) = 0`) --
    // an empty neighborhood, a genuine degeneracy distinct from `n=0`.
    let loess = Loess::new(vec![5.0], vec![1.0], vec![1.0]);
    assert_eq!(loess.predict_direct(5.0), None);
}

#[test]
fn predict_direct_at_a_point_coinciding_with_every_training_x_is_none() {
    // With every training x identical to the query point, the l-th
    // nearest squared distance (`rho`) is exactly 0 -- a zero-width
    // neighborhood, R's own `ehg182(120)` warning case.
    let loess = Loess::new(vec![3.0, 3.0], vec![1.0, 2.0], vec![1.0, 1.0]);
    assert_eq!(loess.predict_direct(3.0), None);
}

#[test]
fn predict_direct_with_every_in_neighborhood_prior_weight_zero_is_none() {
    // The one point strictly inside the tricube neighborhood (u<1) has a
    // prior (observation) weight of exactly 0 -- so its combined weight
    // is 0 too, and every other point sits exactly on the neighborhood
    // boundary (u=1, tricube weight 0 by construction). No point ends up
    // with positive combined weight at all.
    let loess = Loess::new(
        vec![1.0, 2.0, 3.0],
        vec![1.0, 2.0, 3.0],
        vec![0.0, 0.0, 0.0],
    );
    assert_eq!(loess.predict_direct(2.0), None);
}

#[test]
fn predict_direct_falls_back_through_singular_degrees_to_a_weighted_mean() {
    // The query point exactly coincides with a duplicated training x
    // (1.0, 1.0) that also happens to be the only pair inside the tricube
    // neighborhood (the other two training points sit on/outside its
    // boundary). Every included point then has `dx = x - x0 = 0`, so the
    // degree-2 and degree-1 normal equations are both singular (no
    // variation in x within the neighborhood) -- `weighted_poly_fit_at_zero`
    // must fall back twice, down to the degree-0 weighted mean.
    let loess = Loess::new(
        vec![1.0, 1.0, 2.0, 3.0],
        vec![10.0, 20.0, 30.0, 40.0],
        vec![1.0, 1.0, 1.0, 1.0],
    );
    let result = loess
        .predict_direct(1.0)
        .expect("degree-0 fallback must still produce a value");
    assert!(
        (result - 15.0).abs() < 1e-9,
        "expected the weighted mean of the two coincident points (10,20) = 15, got {result}"
    );
}
