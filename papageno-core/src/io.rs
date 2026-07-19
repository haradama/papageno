//! Read -> dereplicate -> filter one sample: `read_fastq`/`FastqRecord`,
//! `derep_fastq`/`Derep`, and `filter_pairs`/`FilterParams`, matching dada2's
//! `ShortRead::FastqStreamer`/`readFastq` (I/O layer), `derepFastq`/
//! `qtables2`, and `fastqPairedFilter` respectively.
//!
//! **Reading.** Not a port of `ShortRead` itself (a general-purpose
//! Bioconductor I/O package) — record parsing and transparent gzip
//! decompression are delegated to
//! [`needletail`](https://github.com/onecodex/needletail), a mature,
//! purpose-built FASTA/FASTQ parser; this is just the thin `FastqRecord`/
//! `read_fastq` shape the rest of the pipeline expects. Sequences are kept
//! as plain ASCII bytes (`A`/`C`/`G`/`T`/`N`, uppercase — matching real
//! Illumina output) rather than dada2's internal `1..5` encoding; callers
//! convert at the boundary into the clustering engine (`sequence::nt2int`).

use std::io;
use std::path::Path;

/// One FASTQ record: sequence and Phred-scaled quality scores (already
/// decoded from ASCII, i.e. `qual[i] = byte - 33` for Phred+33 encoding —
/// dada2's own default and what real Illumina output uses).
#[derive(Clone, Debug)]
pub struct FastqRecord {
    pub id: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

/// Read every record from a (optionally gzipped) FASTQ file.
///
/// Corresponds to the reference's `ShortRead::FastqStreamer`/`yield` at the
/// I/O layer, minus the streaming/chunk windowing (`n=`), which only bounds
/// peak memory and doesn't change output (see `sequenceIO.R`'s own doctest
/// asserting exactly that).
pub fn read_fastq(path: &Path) -> io::Result<Vec<FastqRecord>> {
    let mut reader = needletail::parse_fastx_file(path).map_err(to_io_error)?;
    let mut records = Vec::new();
    while let Some(rec) = reader.next() {
        let rec = rec.map_err(to_io_error)?;
        let qual_ascii = rec.qual().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "FASTQ record missing quality line",
            )
        })?;
        records.push(FastqRecord {
            id: rec.id().to_vec(),
            seq: rec.seq().into_owned(),
            qual: qual_ascii.iter().map(|&b| b.saturating_sub(33)).collect(),
        });
    }
    Ok(records)
}

fn to_io_error<E: std::error::Error>(e: E) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, e.to_string())
}

/* =========================================================================
Dereplication (sequenceIO.R: derepFastq/qtables2)
========================================================================= */

/// Dereplication, matching dada2's `derepFastq`/`qtables2`
/// (`sequenceIO.R:45`/`:150`): group identical sequences, average their
/// per-position quality scores, and sort by abundance descending — the exact
/// input shape [`crate::dada::dada_uniques`] (Phase 3) requires.
///
/// The reference builds this via `ShortRead`'s lexical sort/rank machinery
/// (`srsort`/`srrank`) plus a padded-matrix `rowsum`; this port uses a
/// `HashMap` keyed on the exact sequence instead — simpler, and since every
/// read in a group shares one sequence (hence one length), there's no need
/// for the reference's cross-group NA-padding: each unique's quality vector
/// is just its own length, no wider.
///
/// **Tie-break note**: `order(counts, decreasing=TRUE)` in R is a *stable*
/// sort, and the pre-sort order is lexical-by-sequence (`srrank`'s own
/// ordering) — so ties in abundance are broken by ascending sequence, not
/// insertion/first-seen order. Reproduced explicitly below since Phase 3's
/// clustering depends on the exact input order (see `dada.rs`'s module doc).
use std::collections::HashMap;

/// One dereplicated unique sequence: its abundance and average per-position
/// quality (own length only — see the module doc on why no padding is needed).
#[derive(Clone, Debug, PartialEq)]
pub struct Unique {
    pub seq: Vec<u8>,
    pub abundance: u32,
    pub quals: Vec<f64>,
}

/// The dereplication result: uniques (abundance-descending) plus the
/// original-read -> unique-index map (`derep-class`, `sequenceIO.R:110`).
#[derive(Clone, Debug)]
pub struct Derep {
    pub uniques: Vec<Unique>,
    /// `map[read_index] = unique_index` (0-based; the reference is 1-based).
    pub map: Vec<usize>,
}

/// Dereplicate a set of FASTQ records (`derepFastq`, `sequenceIO.R:45`).
/// Zero-length reads are dropped with their `map` entry left unset —
/// mirroring the reference's `handle.zerolen` default (`qtables2`,
/// `sequenceIO.R:154`), which excludes them and leaves an `NA` in `map`.
pub fn derep_fastq(records: &[FastqRecord]) -> Derep {
    struct Group {
        count: u32,
        qual_sum: Vec<f64>,
    }
    let mut groups: HashMap<&[u8], Group> = HashMap::new();

    for rec in records {
        if rec.seq.is_empty() {
            continue;
        }
        let g = groups.entry(&rec.seq).or_insert_with(|| Group {
            count: 0,
            qual_sum: vec![0.0; rec.seq.len()],
        });
        g.count += 1;
        for (i, &q) in rec.qual.iter().enumerate() {
            g.qual_sum[i] += q as f64;
        }
    }

    let mut uniques: Vec<Unique> = groups
        .into_iter()
        .map(|(seq, g)| {
            let quals = g.qual_sum.iter().map(|&s| s / g.count as f64).collect();
            Unique {
                seq: seq.to_vec(),
                abundance: g.count,
                quals,
            }
        })
        .collect();
    // Abundance descending; ties broken by ascending sequence (see module doc).
    uniques.sort_by(|a, b| {
        b.abundance
            .cmp(&a.abundance)
            .then_with(|| a.seq.cmp(&b.seq))
    });

    let mut index_of: HashMap<&[u8], usize> = HashMap::with_capacity(uniques.len());
    for (i, u) in uniques.iter().enumerate() {
        index_of.insert(&u.seq, i);
    }
    let map = records
        .iter()
        .filter(|r| !r.seq.is_empty())
        .map(|r| index_of[r.seq.as_slice()])
        .collect();

    Derep { uniques, map }
}

/* =========================================================================
filterAndTrim's core per-read-pair filtering (filter.R: fastqPairedFilter)
========================================================================= */

/// `filterAndTrim`'s core per-read-pair filtering pipeline, matching
/// `fastqPairedFilter` (`filter.R:878`) for the common case (`matchIDs=FALSE`,
/// the default — forward/reverse assumed already in lockstep order).
///
/// **Scope note**: `orient.fwd` (primer-orientation sorting) and
/// `rm.lowcomplex` (Shannon-entropy complexity filtering) are not implemented
/// yet — they're less commonly used than the pipeline below, which covers
/// every filter dada2 enables by default. Also not implemented: `matchIDs`
/// (ID-based cross-file re-synchronization) and the reference's chunked
/// streaming (`n=`) — both are I/O/memory concerns rather than filtering
/// semantics; the reference's own doctest confirms chunk size doesn't change
/// output (`sequenceIO.R:39-43`).
///
/// Order of operations below matches the reference exactly (verified against
/// real R): maxLen (raw widths) ->
/// trimLeft -> trimRight -> truncQ (narrow only) -> joint zero-length drop ->
/// min-length-for-truncLen -> truncate to truncLen -> minLen -> maxN ->
/// minQ + maxEE -> rm.phix.
use crate::sequence::rc as reverse_complement;
use std::collections::HashSet;

/// The phiX174 reference genome, copied from dada2's
/// `inst/extdata/phix_genome.fa` (the standard phiX174 sequence spiked into
/// Illumina runs as a control) — embedded directly so the crate needs no
/// external reference files present at runtime.
pub const PHIX_GENOME: &str = include_str!("phix_genome.txt");

/// Per-side filter parameters (`fastqPairedFilter`'s arguments,
/// `filter.R:878`). Use `0`/`usize::MAX`/`f64::INFINITY` for "disabled",
/// matching the reference's own `0`/`Inf` sentinels.
#[derive(Clone, Copy, Debug)]
pub struct FilterParams {
    /// `0` disables truncation on that side (`truncLen`, default `c(0,0)`).
    pub trunc_len: [usize; 2],
    /// Truncate at the first base with quality `<=` this (`truncQ`, default `c(2,2)`).
    pub trunc_q: [u8; 2],
    pub trim_left: [usize; 2],
    pub trim_right: [usize; 2],
    /// `usize::MAX` disables the check (`maxLen`, default `c(Inf,Inf)`).
    pub max_len: [usize; 2],
    pub min_len: [usize; 2],
    /// Counts ALL non-ACGT bases, not literally just `N` (`maxN`, default `c(0,0)`).
    pub max_n: [u32; 2],
    /// `0` disables the check via the `minQ > truncQ` guard (`minQ`, default `c(0,0)`).
    pub min_q: [u8; 2],
    /// `f64::INFINITY` disables the check (`maxEE`, default `c(Inf,Inf)`).
    pub max_ee: [f64; 2],
    pub rm_phix: [bool; 2],
}

impl Default for FilterParams {
    /// The reference's own defaults (`filter.R:878-888`).
    fn default() -> Self {
        FilterParams {
            trunc_len: [0, 0],
            trunc_q: [2, 2],
            trim_left: [0, 0],
            trim_right: [0, 0],
            max_len: [usize::MAX, usize::MAX],
            min_len: [20, 20],
            max_n: [0, 0],
            min_q: [0, 0],
            max_ee: [f64::INFINITY, f64::INFINITY],
            rm_phix: [true, true],
        }
    }
}

/// Filter a batch of forward/reverse read pairs (`fastqPairedFilter`'s core
/// per-chunk pipeline, `matchIDs=FALSE` path). Panics if `fwd`/`rev` differ in
/// length — the reference's own sanity check when `matchIDs=FALSE`
/// (`filter.R:966`).
pub fn filter_pairs(
    fwd: &[FastqRecord],
    rev: &[FastqRecord],
    p: &FilterParams,
) -> (Vec<FastqRecord>, Vec<FastqRecord>) {
    assert_eq!(
        fwd.len(),
        rev.len(),
        "forward/reverse read counts differ (matchIDs=FALSE assumes lockstep order)"
    );

    let mut pairs: Vec<(FastqRecord, FastqRecord)> =
        fwd.iter().cloned().zip(rev.iter().cloned()).collect();

    // (c) maxLen, on RAW (pre-trim) widths.
    pairs.retain(|(f, r)| f.seq.len() <= p.max_len[0] && r.seq.len() <= p.max_len[1]);

    // (d) trimLeft. A read of exactly trim_left bases is dropped (strict `>`
    // — matches R's `width >= trimLeft+1`, not `>= trimLeft`).
    pairs.retain(|(f, r)| f.seq.len() > p.trim_left[0] && r.seq.len() > p.trim_left[1]);
    for (f, r) in pairs.iter_mut() {
        trim_left_inplace(f, p.trim_left[0]);
        trim_left_inplace(r, p.trim_left[1]);
    }

    // (e) trimRight, as two sequential (not merged) stages, matching the reference.
    if p.trim_right[0] > 0 {
        pairs.retain(|(f, _)| f.seq.len() > p.trim_right[0]);
        for (f, _) in pairs.iter_mut() {
            trim_right_inplace(f, p.trim_right[0]);
        }
    }
    if p.trim_right[1] > 0 {
        pairs.retain(|(_, r)| r.seq.len() > p.trim_right[1]);
        for (_, r) in pairs.iter_mut() {
            trim_right_inplace(r, p.trim_right[1]);
        }
    }

    // (f) truncQ: narrow only, independent per side (no filtering yet).
    for (f, r) in pairs.iter_mut() {
        trunc_q_inplace(f, p.trunc_q[0]);
        trunc_q_inplace(r, p.trunc_q[1]);
    }

    // (g) joint zero-length filter: the actual point a pair is dropped for truncQ.
    pairs.retain(|(f, r)| !f.seq.is_empty() && !r.seq.is_empty());

    // (h) min-length-for-truncLen, (i) truncate to truncLen.
    let end_f = trunc_len_target(p.trunc_len[0], p.trim_left[0]);
    let end_r = trunc_len_target(p.trunc_len[1], p.trim_left[1]);
    pairs.retain(|(f, r)| {
        end_f.is_none_or(|e| f.seq.len() >= e) && end_r.is_none_or(|e| r.seq.len() >= e)
    });
    for (f, r) in pairs.iter_mut() {
        if let Some(e) = end_f {
            f.seq.truncate(e);
            f.qual.truncate(e);
        }
        if let Some(e) = end_r {
            r.seq.truncate(e);
            r.qual.truncate(e);
        }
    }

    // (j) minLen, on the final trimmed/truncated length.
    pairs.retain(|(f, r)| f.seq.len() >= p.min_len[0] && r.seq.len() >= p.min_len[1]);

    // (k) maxN (counts ALL non-ACGT bytes, matching alphabetFrequency(...)[,"other"]).
    pairs.retain(|(f, r)| {
        count_non_acgt(&f.seq) <= p.max_n[0] && count_non_acgt(&r.seq) <= p.max_n[1]
    });

    // (l) minQ + maxEE, on the fully trimmed/truncated read.
    pairs.retain(|(f, r)| {
        let mut keep = true;
        if p.min_q[0] > p.trunc_q[0] {
            keep &= f.qual.iter().copied().min().unwrap_or(0) > p.min_q[0];
        }
        if p.max_ee[0].is_finite() {
            keep &= matrix_ee(&f.qual) <= p.max_ee[0];
        }
        if p.min_q[1] > p.trunc_q[1] {
            keep &= r.qual.iter().copied().min().unwrap_or(0) > p.min_q[1];
        }
        if p.max_ee[1].is_finite() {
            keep &= matrix_ee(&r.qual) <= p.max_ee[1];
        }
        keep
    });

    // (n) rm.phix, on the fully trimmed/truncated sequence, after quality filters.
    if p.rm_phix[0] || p.rm_phix[1] {
        const WORD_SIZE: usize = 16;
        let phix: Vec<u8> = PHIX_GENOME.trim().bytes().collect();
        let phix_rc = reverse_complement(&phix);
        // The reference genome (and hence its k-mer set) is the same for
        // every read, so build each RefKmers once here rather than
        // per-read — this used to dominate the profile (see git history).
        let phix_kmers = RefKmers::build(&phix, WORD_SIZE);
        let phix_rc_kmers = RefKmers::build(&phix_rc, WORD_SIZE);
        pairs.retain(|(f, r)| {
            let mut is_phi = false;
            if p.rm_phix[0] {
                is_phi |= is_phix_match(&f.seq, &phix_kmers, &phix_rc_kmers);
            }
            if p.rm_phix[1] {
                is_phi |= is_phix_match(&r.seq, &phix_kmers, &phix_rc_kmers);
            }
            !is_phi
        });
    }

    pairs.into_iter().unzip()
}

fn trim_left_inplace(rec: &mut FastqRecord, n: usize) {
    rec.seq.drain(..n);
    rec.qual.drain(..n);
}

fn trim_right_inplace(rec: &mut FastqRecord, n: usize) {
    let keep = rec.seq.len() - n;
    rec.seq.truncate(keep);
    rec.qual.truncate(keep);
}

/// Truncate at the first base whose quality is `<=` `trunc_q` — a leftmost
/// scan, first-hit-wins (`ShortRead::trimTails`, empirically verified against
/// real R).
fn trunc_q_inplace(rec: &mut FastqRecord, trunc_q: u8) {
    if let Some(pos) = rec.qual.iter().position(|&q| q <= trunc_q) {
        rec.seq.truncate(pos);
        rec.qual.truncate(pos);
    }
}

/// The post-trimLeft target length for `truncLen`, or `None` if disabled
/// (`truncLen <= trimLeft`, which includes the default `truncLen=0`).
fn trunc_len_target(trunc_len: usize, trim_left: usize) -> Option<usize> {
    if trunc_len <= trim_left {
        None
    } else {
        Some(trunc_len - trim_left)
    }
}

/// Counts bytes that aren't `A`/`C`/`G`/`T` (`.nFilter`, `filter.R:1291` —
/// `alphabetFrequency(..., baseOnly=TRUE)[,"other"]`, which is every
/// non-ACGT character, not literally just `N`).
fn count_non_acgt(seq: &[u8]) -> u32 {
    seq.iter()
        .filter(|&&b| !matches!(b, b'A' | b'C' | b'G' | b'T'))
        .count() as u32
}

/// Expected errors: `sum(10^(-Q/10))` over the (already fully trimmed) read
/// (`C_matrixEE`, `filter.cpp:35`).
fn matrix_ee(qual: &[u8]) -> f64 {
    qual.iter().map(|&q| 10f64.powf(-(q as f64) / 10.0)).sum()
}

/// A reference genome's non-overlapping word-hash k-mer set (`C_matchRef`,
/// `filter.cpp:6`), precomputed once and reused across every read — building
/// it is O(genome length) and the genome never changes between reads, so
/// redoing it per-read (the original, much slower approach here) was pure
/// waste. Exact byte-slice equality throughout (a plain `HashSet<Vec<u8>>`),
/// so this is a pure hoist with no change to which k-mers count as a match.
struct RefKmers {
    kmers: HashSet<Vec<u8>>,
    word_size: usize,
}

impl RefKmers {
    /// Builds the k-mer set from a *circular* reference (its first
    /// `word_size` bases are appended to its end before building the k-mer
    /// set) since phiX174 is itself a circular genome.
    fn build(reference: &[u8], word_size: usize) -> Self {
        let mut kmers = HashSet::with_capacity(reference.len());
        if reference.len() >= word_size {
            let mut extended = reference.to_vec();
            extended.extend_from_slice(&reference[..word_size]);
            for i in 0..reference.len() {
                kmers.insert(extended[i..i + word_size].to_vec());
            }
        }
        RefKmers { kmers, word_size }
    }
}

#[cfg(test)]
mod internal_tests {
    use super::*;

    #[test]
    fn ref_kmers_build_on_a_reference_shorter_than_word_size_is_empty() {
        // `RefKmers::build` is only ever called (via `filter_pairs`) against
        // the full embedded phiX genome, always far longer than
        // `WORD_SIZE=16` -- the "reference itself is too short" branch is
        // unreachable through that public path, but is real, general logic
        // worth confirming directly: a 5-base reference with word_size=16
        // must produce an empty k-mer set rather than panicking on an
        // out-of-range slice.
        let refkmers = RefKmers::build(b"ACGTA", 16);
        assert!(refkmers.kmers.is_empty());
    }
}

/// Count of non-overlapping word-hash hits of `seq` against a precomputed
/// [`RefKmers`] (`C_matchRef`, `filter.cpp:6`).
///
/// Reproduces a real off-by-one in the reference: in non-overlapping mode,
/// after a hit at position `j` the loop body advances `j` by `word_size`,
/// and the for-loop's own increment *also* fires — so the next scanned
/// position is `j + word_size + 1`, one base past a true non-overlapping
/// boundary. This is upstream behavior to replicate exactly, not a bug to fix.
fn match_ref_count(seq: &[u8], reference: &RefKmers, non_overlapping: bool) -> u32 {
    let word_size = reference.word_size;
    if reference.kmers.is_empty() || seq.len() < word_size {
        return 0;
    }
    let mut count = 0u32;
    let mut j = 0usize;
    let last = seq.len() - word_size;
    while j <= last {
        if reference.kmers.contains(&seq[j..j + word_size]) {
            count += 1;
            if non_overlapping {
                j += word_size;
            }
        }
        j += 1;
    }
    count
}

/// `isPhiX` (`filter.R:1180`): matches against the genome and its reverse
/// complement independently, either counting as a hit.
fn is_phix_match(seq: &[u8], phix: &RefKmers, phix_rc: &RefKmers) -> bool {
    const MIN_MATCHES: u32 = 2;
    match_ref_count(seq, phix, true) >= MIN_MATCHES
        || match_ref_count(seq, phix_rc, true) >= MIN_MATCHES
}
