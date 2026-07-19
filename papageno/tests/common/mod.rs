//! Fully synthetic (never real/biological) paired-end read generation, used
//! by this crate's own coverage-oriented tests to exercise `evaluate_trial`/
//! `run_search`/the CLI end-to-end without depending on real sequencing
//! data. Deterministic (seeded), fast, and self-contained.
#![allow(dead_code)]

use papageno::subsample::SampleReads;
use papageno_core::io::FastqRecord;

/// A deterministic pseudo-random ACGT sequence -- not derived from any real
/// organism, just diverse enough (no long homopolymers/periodicity) for the
/// pipeline's kmer/alignment/error-model steps to behave sensibly.
pub fn synthetic_genome(len: usize, seed: u32) -> Vec<u8> {
    let bases = [b'A', b'C', b'G', b'T'];
    let mut seq = Vec::with_capacity(len);
    let mut x = seed | 1;
    for _ in 0..len {
        x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        seq.push(bases[((x >> 16) % 4) as usize]);
    }
    seq
}

pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            other => other,
        })
        .collect()
}

/// Per-position, per-read quality scores spanning a real spread (~Q15-Q40,
/// like actual Illumina output's per-cycle quality decay) rather than one
/// flat value -- `learnErrors`' loess error-rate fit needs multiple
/// distinct quality values to have anything to interpolate across; an
/// all-identical quality degenerates to a single data point and the fit
/// has nothing to predict beyond it.
fn synthetic_qual(len: usize, read_idx: usize) -> Vec<u8> {
    (0..len)
        .map(|pos| (15 + (pos * 7 + read_idx * 3) % 25) as u8)
        .collect()
}

/// All 12 possible (from, to) substitution pairs over A/C/G/T -- cycling
/// through every one of these (not just one fixed direction) gives
/// `learnErrors`' loess error-rate fit real per-transition-type data to
/// work with, matching what real sequencing error actually looks like
/// (errors happen in every direction, not just one).
const SUB_PAIRS: [(u8, u8); 12] = [
    (b'A', b'C'),
    (b'A', b'G'),
    (b'A', b'T'),
    (b'C', b'A'),
    (b'C', b'G'),
    (b'C', b'T'),
    (b'G', b'A'),
    (b'G', b'C'),
    (b'G', b'T'),
    (b'T', b'A'),
    (b'T', b'C'),
    (b'T', b'G'),
];

/// One synthetic paired-end sample: `n` read pairs sharing an 80bp genome
/// (forward = genome[0..fwd_len], reverse = revcomp(genome[30..30+rev_len]),
/// a genuine ~20bp overlap so `mergePairs` succeeds). `n_mutant_copies`
/// copies of each of the 12 possible substitution directions (at 12
/// distinct positions, each copy at a different simulated quality) are
/// mixed in among `n` otherwise-identical reads, so `learnErrors`' loess
/// error-rate fit has real, direction-diverse transition data at multiple
/// quality levels to interpolate across -- not a degenerate single-point
/// fit.
pub fn synthetic_sample(name: &str, seed: u32, n: usize, n_mutant_copies: usize) -> SampleReads {
    let genome = synthetic_genome(80, seed);
    let fwd_len = 50;
    let rev_start = 30;
    let rev_len = 50;

    let mut fwd = Vec::new();
    let mut rev = Vec::new();
    let mut push_pair = |i: usize, fseq: Vec<u8>, rseq: Vec<u8>| {
        fwd.push(FastqRecord {
            id: format!("r{i}").into_bytes(),
            seq: fseq,
            qual: synthetic_qual(fwd_len, i),
        });
        rev.push(FastqRecord {
            id: format!("r{i}").into_bytes(),
            seq: rseq,
            qual: synthetic_qual(rev_len, i + 1),
        });
    };

    // Independently mutate BOTH forward and reverse reads (real Illumina R1/
    // R2 reads have their own, independent error profiles) -- an
    // all-identical reverse set would dereplicate to a single unique with
    // zero substitution diversity, leaving `learnErrors`' reverse-direction
    // loess fit with no off-diagonal data to interpolate at all.
    let mut i = 0;
    for copy in 0..n_mutant_copies {
        for (slot, &(_from, to)) in SUB_PAIRS.iter().enumerate() {
            let pos = 5 + slot * 3 + copy; // 12 distinct, spread-out positions per copy
            let mut fseq = genome[0..fwd_len].to_vec();
            fseq[pos] = to;
            let mut rseq = revcomp(&genome[rev_start..rev_start + rev_len]);
            let rpos = (pos + 17) % rev_len; // different offset so fwd/rev mutations don't coincide
            rseq[rpos] = to;
            push_pair(i, fseq, rseq);
            i += 1;
        }
    }
    while i < n {
        push_pair(
            i,
            genome[0..fwd_len].to_vec(),
            revcomp(&genome[rev_start..rev_start + rev_len]),
        );
        i += 1;
    }

    SampleReads {
        name: name.to_string(),
        fwd,
        rev,
    }
}

/// [`synthetic_sample`], written out as a real (temp-file) gzip-free FASTQ
/// pair -- for tests that need actual file paths (CLI-level tests,
/// `load_and_subsample`), not in-memory `SampleReads`.
pub fn write_synthetic_fastq_pair(
    seed: u32,
    n: usize,
    n_mutants: usize,
) -> (tempfile::NamedTempFile, tempfile::NamedTempFile) {
    use std::io::Write;
    let sample = synthetic_sample("tmp", seed, n, n_mutants);
    let mut fwd_f = tempfile::Builder::new()
        .suffix(".fastq")
        .tempfile()
        .unwrap();
    let mut rev_f = tempfile::Builder::new()
        .suffix(".fastq")
        .tempfile()
        .unwrap();
    let ascii_qual = |q: &[u8]| -> String { q.iter().map(|&p| (p + 33) as char).collect() };
    for (f, r) in sample.fwd.iter().zip(sample.rev.iter()) {
        writeln!(
            fwd_f,
            "@{}\n{}\n+\n{}",
            String::from_utf8_lossy(&f.id),
            String::from_utf8_lossy(&f.seq),
            ascii_qual(&f.qual)
        )
        .unwrap();
        writeln!(
            rev_f,
            "@{}\n{}\n+\n{}",
            String::from_utf8_lossy(&r.id),
            String::from_utf8_lossy(&r.seq),
            ascii_qual(&r.qual)
        )
        .unwrap();
    }
    fwd_f.flush().unwrap();
    rev_f.flush().unwrap();
    (fwd_f, rev_f)
}
