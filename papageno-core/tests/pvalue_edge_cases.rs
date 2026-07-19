//! Direct numerical edge-case checks for `pvalue.rs`'s public Poisson/
//! incomplete-gamma API -- pure math, no sequences or FASTQ involved.

use papageno_core::pvalue::{calc_pa, get_pa, ppois};

#[test]
fn ppois_lambda_zero_is_the_degenerate_case() {
    // X is always exactly 0 when lambda=0 -- P(X<=x) is 1 for every x>=0,
    // P(X>x) is 0 for every x>=0. Matches real R's own `ppois(., 0, .)`.
    assert_eq!(ppois(0.0, 0.0, true), 1.0);
    assert_eq!(ppois(5.0, 0.0, true), 1.0);
    assert_eq!(ppois(0.0, 0.0, false), 0.0);
    assert_eq!(ppois(5.0, 0.0, false), 0.0);
}

#[test]
fn ppois_over_a_wide_grid_of_x_and_lambda_stays_in_0_1_and_never_panics() {
    // A broad sweep across many orders of magnitude of both `x` and
    // `lambda` -- deliberately includes extreme, lopsided (a, lambda)
    // ratios (the regime that exercises `gamma_cf`'s Lentz continued-
    // fraction underflow safeguards) alongside typical dada2-scale values.
    let xs = [0.0, 1.0, 2.0, 5.0, 10.0, 50.0, 1e3, 1e6, 1e9];
    let lambdas = [
        1e-300, 1e-30, 1e-10, 1e-3, 0.5, 1.0, 2.0, 10.0, 1e3, 1e6, 1e9, 1e12, 1e30, 1e300,
    ];
    for &x in &xs {
        for &lambda in &lambdas {
            for &lower_tail in &[true, false] {
                let p = ppois(x, lambda, lower_tail);
                assert!(
                    (0.0..=1.0).contains(&p),
                    "ppois({x}, {lambda}, {lower_tail}) = {p} out of [0,1]"
                );
            }
        }
    }
}

#[test]
fn calc_pa_and_get_pa_stay_well_formed_across_a_wide_parameter_sweep() {
    let reads_options = [1u32, 2, 10, 1_000, 1_000_000];
    let e_reads_options = [1e-10, 1e-7, 1e-3, 1.0, 100.0, 1e6, 1e12];
    for &reads in &reads_options {
        for &e_reads in &e_reads_options {
            for &prior in &[true, false] {
                let p = calc_pa(reads, e_reads, prior);
                assert!(p.is_finite(), "calc_pa({reads}, {e_reads}, {prior}) = {p}");
            }
        }
    }

    let lambdas = [0.0, 1e-300, 1e-10, 0.5, 1.0, 100.0, 1e9];
    for &lambda in &lambdas {
        for &hamming in &[0u32, 1, 5] {
            for &bi_reads in &[1u32, 100, 1_000_000] {
                for &raw_reads in &[1u32, 2, 100] {
                    for &raw_prior in &[true, false] {
                        for &detect_singletons in &[true, false] {
                            let p = get_pa(
                                lambda,
                                hamming,
                                bi_reads,
                                raw_reads,
                                raw_prior,
                                detect_singletons,
                            );
                            assert!(
                                (0.0..=1.0).contains(&p) || p.is_nan() == false,
                                "get_pa(...) = {p}"
                            );
                        }
                    }
                }
            }
        }
    }
}
