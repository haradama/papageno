//! dada2's own real, R-level defaults (`dada.R:1-27`), kept here as the
//! single copy within this crate (rather than duplicated in `main.rs` and
//! every test). Keep it in sync by hand if dada2's own defaults ever change.

use papageno_core::align::AlignParams;
use papageno_core::dada::DadaOpts;

pub fn real_dada_opts() -> DadaOpts {
    DadaOpts {
        align: AlignParams {
            match_: 5,
            mismatch: -4,
            gap_p: -8,
            homo_gap_p: -8,
            use_kmers: true,
            kdist_cutoff: 0.42,
            band: 16,
            vectorized_alignment: true,
            gapless: true,
        },
        omega_a: 1e-40,
        omega_p: 1e-4,
        omega_c: 1e-40,
        detect_singletons: false,
        max_clust: 0,
        min_fold: 1.0,
        min_hamming: 1,
        min_abund: 1,
        use_quals: true,
        greedy: true,
    }
}
