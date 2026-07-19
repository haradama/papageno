//! `real_dada_opts` is a pure, argument-free constant-builder -- confirm it
//! actually matches dada2's own real R-level defaults it's meant to mirror.

use papageno::defaults::real_dada_opts;

#[test]
fn real_dada_opts_matches_dada2s_documented_defaults() {
    let opts = real_dada_opts();

    assert_eq!(opts.align.match_, 5);
    assert_eq!(opts.align.mismatch, -4);
    assert_eq!(opts.align.gap_p, -8);
    assert!(opts.align.use_kmers);
    assert!(opts.align.vectorized_alignment);
    assert!(opts.align.gapless);
    assert_eq!(opts.omega_a, 1e-40);
    assert_eq!(opts.omega_p, 1e-4);
    assert_eq!(
        opts.max_clust, 0,
        "0 means unlimited, matching dada2's own sentinel"
    );
    assert!(!opts.detect_singletons);
    assert!(opts.use_quals);
    assert!(opts.greedy);
}
