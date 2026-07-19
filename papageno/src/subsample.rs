//! Read every sample's FASTQ pair fully once, then draw a single seeded
//! random subsample per sample -- reused unmodified by every subsequent
//! trial. This is the "load and subsample once" half of the tool's core
//! efficiency principle (see `trial.rs` for the other half, "statistics not
//! sequences"): no trial ever re-reads or re-decompresses a FASTQ file.

use anyhow::{Context, Result};
use papageno_core::io::{read_fastq, FastqRecord};
use rand::rngs::StdRng;
use rand::seq::index::sample;
use rand::SeedableRng;
use std::path::Path;

/// One sample's pre-loaded, pre-subsampled forward/reverse reads.
pub struct SampleReads {
    pub name: String,
    pub fwd: Vec<FastqRecord>,
    pub rev: Vec<FastqRecord>,
}

/// Read `fwd_path`/`rev_path` in full, then keep a random `fraction` of the
/// read pairs (same indices on both sides, so pairing survives). `fraction
/// >= 1.0` keeps everything (useful as a full-scale confirmation run, see
/// `main.rs`). Deterministic given `seed`.
pub fn load_and_subsample(
    name: &str,
    fwd_path: &Path,
    rev_path: &Path,
    fraction: f64,
    seed: u64,
) -> Result<SampleReads> {
    let fwd_all =
        read_fastq(fwd_path).with_context(|| format!("reading {}", fwd_path.display()))?;
    let rev_all =
        read_fastq(rev_path).with_context(|| format!("reading {}", rev_path.display()))?;
    anyhow::ensure!(
        fwd_all.len() == rev_all.len(),
        "{name}: forward/reverse read counts differ ({} vs {})",
        fwd_all.len(),
        rev_all.len()
    );

    if fraction >= 1.0 || fwd_all.is_empty() {
        return Ok(SampleReads {
            name: name.to_string(),
            fwd: fwd_all,
            rev: rev_all,
        });
    }

    let n = fwd_all.len();
    let k = ((n as f64) * fraction).round().clamp(1.0, n as f64) as usize;
    // Per-sample seed derivation keeps the overall run reproducible from one
    // top-level `--seed` while still giving every sample an independent draw
    // (not literally the same subsample indices repeated across samples).
    let mut rng = StdRng::seed_from_u64(seed ^ (fnv1a(name.as_bytes())));
    let mut idx: Vec<usize> = sample(&mut rng, n, k).into_iter().collect();
    idx.sort_unstable();

    let fwd: Vec<FastqRecord> = idx.iter().map(|&i| fwd_all[i].clone()).collect();
    let rev: Vec<FastqRecord> = idx.iter().map(|&i| rev_all[i].clone()).collect();
    Ok(SampleReads {
        name: name.to_string(),
        fwd,
        rev,
    })
}

/// A small, dependency-free FNV-1a hash, used only to derive a distinct
/// per-sample RNG seed from the sample name -- not a cryptographic use.
fn fnv1a(bytes: &[u8]) -> u64 {
    let mut hash: u64 = 0xcbf29ce484222325;
    for &b in bytes {
        hash ^= b as u64;
        hash = hash.wrapping_mul(0x100000001b3);
    }
    hash
}
