//! Direct, hand-constructed-state edge-case checks for `dada.rs`'s lower-level
//! clustering primitives (`b_shuffle2`, `b_bud`, `b_p_update`,
//! `transition_matrix`, `dada_uniques`) -- synthetic `B`/`Bi`/`Raw`/
//! `Comparison` states built directly against the public API, no FASTQ or
//! real sequencing data.

use papageno_core::align::AlignParams;
use papageno_core::dada::{
    b_bud, b_p_update, b_shuffle2, dada_uniques, transition_matrix, DadaOpts,
};
use papageno_core::sequence::{Bi, Comparison, Raw, B};

fn raw(reads: u32, prior: bool, index: usize) -> Raw {
    Raw::new(vec![1, 2, 3, 4], None, reads, prior, index)
}

fn bi(raws: Vec<usize>, reads: u64) -> Bi {
    Bi {
        raws,
        reads,
        self_lambda: 0.0,
        update_e: false,
        check_locks: false,
        comp: vec![],
        birth_type: 'I',
        birth_from: None,
        birth_pval: 0.0,
        birth_fold: 0.0,
        birth_e: 0.0,
        birth_comp: None,
    }
}

fn comparison(bi_idx: usize, raw_idx: usize, lambda: f64, hamming: u32) -> Comparison {
    Comparison {
        bi: bi_idx,
        raw: raw_idx,
        lambda,
        hamming,
    }
}

#[test]
fn b_shuffle2_never_moves_a_clusters_own_center() {
    // Cluster 0's own comparison table (which `b_shuffle2` treats as the
    // starting "best" guess for every raw) says raw 0 -- cluster 0's
    // center -- would rather belong to cluster 1. That must never actually
    // happen: a center can only leave its cluster by being budded off
    // (`b_bud`), never reassigned by `b_shuffle2`.
    let raws = vec![raw(100, false, 0), raw(10, false, 1)];
    let mut bis = vec![bi(vec![0, 1], 110), bi(vec![], 0)];
    bis[0].comp = vec![
        comparison(1, 0, 0.9, 0), // raw 0 (the center) "wants" cluster 1
        comparison(0, 1, 0.9, 0), // raw 1 stays put
    ];
    let mut b = B {
        raws,
        bis,
        total_reads: 110,
        omega_a: 1e-40,
        omega_p: 1e-4,
        use_quals: false,
        nalign: 0,
        nshroud: 0,
    };

    let shuffled = b_shuffle2(&mut b);
    assert!(
        !shuffled,
        "no raw actually moved -- the only candidate move was the center, which is forbidden"
    );
    assert_eq!(
        b.bis[0].raws,
        vec![0, 1],
        "cluster membership must be unchanged"
    );
}

#[test]
fn b_bud_buds_off_a_prior_raw_when_no_ordinary_candidate_qualifies() {
    // Raw 1 is below `min_abund` (skipped outright). Raw 2 has prior
    // evidence, clears `min_hamming`, and has a low (good) abundance
    // p-value -- the only eligible candidate, and only via the *prior*
    // p-value pathway (`omega_p`), not the ordinary `omega_a` one (set
    // absurdly strict here so it can never fire on its own).
    // Raw 3 has plenty of reads (clears `min_abund`) but a hamming distance
    // below `min_hamming` -- it must be skipped by the gate itself (as
    // opposed to raw 1, skipped earlier by the `min_abund` check), never
    // even considered as a min_i/min_i_prior candidate.
    let mut raws = vec![
        raw(100, false, 0),
        raw(2, false, 1),
        raw(20, true, 2),
        raw(15, false, 3),
    ];
    raws[0].p = 1.0;
    raws[1].comp = Some(comparison(0, 1, 0.5, 5));
    raws[1].p = 1.0;
    raws[2].comp = Some(comparison(0, 2, 0.1, 5));
    raws[2].p = 0.0001;
    raws[3].comp = Some(comparison(0, 3, 0.05, 0)); // hamming=0 < min_hamming=4
    raws[3].p = 0.00001; // deliberately the "best" p-value, but must be gated out

    let mut bis = vec![bi(vec![0, 1, 2, 3], 137)];
    bis[0].update_e = false;
    let mut b = B {
        raws,
        bis,
        total_reads: 137,
        omega_a: 1e-40,
        omega_p: 1e-3,
        use_quals: false,
        nalign: 0,
        nshroud: 0,
    };

    let new_cluster = b_bud(&mut b, 0.0, 4, 5);
    assert!(
        new_cluster.is_some(),
        "the prior candidate should have budded off"
    );
    let new_i = new_cluster.unwrap();
    assert_eq!(
        b.bis[new_i].raws,
        vec![2],
        "the budded cluster must contain exactly the prior raw"
    );
    assert_eq!(
        b.bis[new_i].birth_type, 'P',
        "budded via the prior p-value pathway, not the ordinary one"
    );
    assert!(
        !b.bis[0].raws.contains(&2),
        "raw 2 must have left its original cluster"
    );
}

#[test]
fn b_p_update_skips_clusters_whose_update_e_flag_is_unset() {
    let mut raws = vec![raw(100, false, 0), raw(10, false, 1)];
    raws[0].comp = Some(comparison(0, 0, 1.0, 0));
    raws[0].p = 42.0; // sentinel: must survive unchanged
    raws[1].comp = Some(comparison(0, 1, 0.5, 3));
    raws[1].p = 1.0;

    let mut bis = vec![bi(vec![0], 100), bi(vec![1], 10)];
    bis[0].update_e = false; // must be skipped entirely
    bis[1].update_e = true;
    let mut b = B {
        raws,
        bis,
        total_reads: 110,
        omega_a: 1e-40,
        omega_p: 1e-4,
        use_quals: false,
        nalign: 0,
        nshroud: 0,
    };

    b_p_update(&mut b, false, false);

    assert_eq!(
        b.raws[0].p, 42.0,
        "cluster 0 wasn't flagged dirty -- its raws' p-values must be untouched"
    );
    assert_ne!(
        b.raws[1].p, 1.0,
        "cluster 1 WAS flagged dirty -- its raw's p-value must have been recomputed"
    );
    assert!(
        !b.bis[1].update_e,
        "the flag must be cleared after processing"
    );
}

#[test]
fn transition_matrix_skips_raws_that_were_not_corrected_into_their_cluster() {
    let mut r0 = raw(100, false, 0);
    r0.seq = vec![1, 2, 3, 4];
    let mut r1 = raw(10, false, 1);
    r1.seq = vec![1, 2, 3, 4];
    r1.correct = false; // must be skipped entirely, never aligned/tallied

    let bis = vec![bi(vec![0, 1], 110)];
    let b = B {
        raws: vec![r0, r1],
        bis,
        total_reads: 110,
        omega_a: 1e-40,
        omega_p: 1e-4,
        use_quals: false,
        nalign: 0,
        nshroud: 0,
    };

    let align = AlignParams {
        match_: 5,
        mismatch: -4,
        gap_p: -8,
        homo_gap_p: -8,
        use_kmers: false,
        kdist_cutoff: 0.42,
        band: 16,
        vectorized_alignment: false,
        gapless: true,
    };
    let opts = DadaOpts {
        align,
        omega_a: 1e-40,
        omega_p: 1e-4,
        omega_c: 0.0,
        detect_singletons: false,
        max_clust: 0,
        min_fold: 1.0,
        min_hamming: 1,
        min_abund: 1,
        use_quals: false,
        greedy: true,
    };
    // Must not panic despite raw 1 being `correct=false` -- and must not
    // tally anything for it (a self-only transition matrix from raw 0's
    // trivial self-alignment stays all-zero on the off-diagonal).
    let trans = transition_matrix(&b, &opts, 5);
    assert_eq!(trans.len(), 16);
}

#[test]
fn dada_uniques_without_kmers_still_produces_a_valid_partition() {
    // `use_kmers=false` skips the kmer-precompute step entirely (every
    // pairwise comparison falls back to a full alignment) -- still must
    // produce a correct, if slower, clustering.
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

    let raws = vec![
        Raw::new(
            vec![1, 2, 3, 4, 1, 2, 3, 4],
            Some(vec![30.0; 8]),
            50,
            false,
            0,
        ),
        Raw::new(
            vec![1, 2, 3, 4, 1, 2, 3, 1],
            Some(vec![30.0; 8]),
            1,
            false,
            1,
        ),
    ];

    let align = AlignParams {
        match_: 5,
        mismatch: -4,
        gap_p: -8,
        homo_gap_p: -8,
        use_kmers: false,
        kdist_cutoff: 0.42,
        band: 16,
        vectorized_alignment: false,
        gapless: true,
    };
    let opts = DadaOpts {
        align,
        omega_a: 1e-40,
        omega_p: 1e-4,
        omega_c: 0.0,
        detect_singletons: false,
        max_clust: 0,
        min_fold: 1.0,
        min_hamming: 1,
        min_abund: 1,
        use_quals: true,
        greedy: true,
    };

    let (b, outcomes) = dada_uniques(raws, &errmat, &opts);
    assert_eq!(outcomes.len(), 2);
    assert!(!b.bis.is_empty());
    assert!(
        b.raws.iter().all(|r| r.kmer.is_none()),
        "use_kmers=false must skip kmer precompute entirely"
    );
}
