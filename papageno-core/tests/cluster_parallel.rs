//! Validates `cluster::b_compare`'s rayon-parallelized path (Phase 7):
//! forces the SAME `B` state through the parallel and sequential code paths
//! (via `b_compare_with_threshold`'s explicit threshold) on a raw set large
//! enough (600 raws) to actually exercise the parallel branch, and checks
//! every mutated field ends up byte-identical. The port's other clustering
//! tests all use small (<10 raw) corpora that never cross
//! `PARALLEL_THRESHOLD`, so they don't exercise this path at all — this test
//! exists specifically to cover it.

use papageno_core::dada::b_compare_with_threshold;
use papageno_core::dada::b_new;
use papageno_core::sequence::Raw;
mod common;
use common::RRng;
use papageno_core::align::AlignParams;

fn random_seq(rng: &mut RRng, len: usize) -> Vec<u8> {
    (0..len)
        .map(|_| 1 + (rng.unif_rand() * 4.0) as u8)
        .collect()
}

#[test]
fn b_compare_parallel_matches_sequential() {
    const N: usize = 600; // comfortably above PARALLEL_THRESHOLD
    let mut rng = RRng::new(20260716);

    let align = AlignParams {
        match_: 5,
        mismatch: -4,
        gap_p: -8,
        homo_gap_p: -8,
        use_kmers: true,
        kdist_cutoff: 0.42,
        band: 16,
        vectorized_alignment: false,
        gapless: true,
    };

    let mut raws: Vec<Raw> = (0..N)
        .map(|i| {
            let len = 200 + (rng.unif_rand() * 100.0) as usize;
            let seq = random_seq(&mut rng, len);
            let quals: Vec<f64> = (0..len).map(|_| 20.0 + rng.unif_rand() * 20.0).collect();
            // Strictly descending abundance guarantees raws[0] is the most
            // abundant raw -- b_new's real precondition (see cluster.rs's
            // module doc on the `Bi::raws[0] == center` invariant).
            Raw::new(seq, Some(quals), (N - i) as u32, false, i)
        })
        .collect();

    for raw in raws.iter_mut() {
        raw.compute_kmers(align.gapless);
    }

    // Synthetic error matrix (per-transition rates over 16 rows x 41 cols).
    const NROW: usize = 16;
    const NCOL: usize = 41;
    let mut errmat = vec![vec![0.0f64; NCOL]; NROW];
    for t in 0..NROW {
        let (nti0, nti1) = (t / 4, t % 4);
        for q in 0..NCOL {
            let mut err = 10f64.powf(-(q as f64) / 10.0);
            if err > 0.75 {
                err = 0.75;
            }
            errmat[t][q] = if nti0 == nti1 { 1.0 - err } else { err / 3.0 };
        }
    }

    let mut b_parallel = b_new(raws.clone(), 1e-40, 1e-4, true);
    let mut b_sequential = b_new(raws, 1e-40, 1e-4, true);

    // kdist_cutoff=1.0 for the very first comparison, matching run_dada's
    // own hardcoded first call (cluster.rs's b_compare doc).
    let mut initial_align = align;
    initial_align.kdist_cutoff = 1.0;

    b_compare_with_threshold(&mut b_parallel, 0, &errmat, &initial_align, true, 0); // force parallel
    b_compare_with_threshold(
        &mut b_sequential,
        0,
        &errmat,
        &initial_align,
        true,
        usize::MAX,
    ); // force sequential

    assert_eq!(b_parallel.nalign, b_sequential.nalign, "nalign");
    assert_eq!(b_parallel.nshroud, b_sequential.nshroud, "nshroud");
    assert_eq!(
        b_parallel.bis[0].self_lambda, b_sequential.bis[0].self_lambda,
        "self_lambda"
    );

    assert_eq!(
        b_parallel.bis[0].comp.len(),
        b_sequential.bis[0].comp.len(),
        "comp len"
    );
    for (cp, cs) in b_parallel.bis[0]
        .comp
        .iter()
        .zip(b_sequential.bis[0].comp.iter())
    {
        assert_eq!(cp.bi, cs.bi);
        assert_eq!(cp.raw, cs.raw);
        assert_eq!(cp.lambda, cs.lambda, "lambda for raw {}", cp.raw);
        assert_eq!(cp.hamming, cs.hamming, "hamming for raw {}", cp.raw);
    }

    for idx in 0..N {
        assert_eq!(
            b_parallel.raws[idx].e_minmax, b_sequential.raws[idx].e_minmax,
            "e_minmax[{idx}]"
        );
        match (b_parallel.raws[idx].comp, b_sequential.raws[idx].comp) {
            (Some(cp), Some(cs)) => {
                assert_eq!(cp.lambda, cs.lambda, "raw[{idx}].comp.lambda");
                assert_eq!(cp.hamming, cs.hamming, "raw[{idx}].comp.hamming");
            }
            (None, None) => {}
            _ => panic!("raw[{idx}].comp presence differs between parallel and sequential"),
        }
    }
}
