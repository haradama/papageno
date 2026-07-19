//! Low-level sequence primitives: encoding, kmer vectors/distances, and the
//! `Raw`/`Bi`/`B` clustering containers. Matches dada2's `misc.cpp`
//! (encoding), `kmers.cpp` (kmer), and `containers.cpp` (containers).
//!
//! `Raw`/`Bi`/`B` mirror the reference's `Raw`/`Bi`/`B` structs, but as an
//! arena: `B` owns a `Vec<Raw>`, and `Bi::raws` stores indices into it instead
//! of `Raw**` pointers. `Bi::raws[0]` is always the cluster's center — this is
//! not a Rust-specific choice, it's the reference's own invariant (the center
//! is inserted first and is the only raw a shuffle never removes; see
//! `dada.rs`'s module docs for the full argument), reproduced deliberately
//! since `b_bud`'s "r=0 is the center" and `b_shuffle2`'s swap-remove ordering
//! both depend on it.

/* -------------------------------------------------------------------------
Encoding (misc.cpp)
------------------------------------------------------------------------- */

/// Internal alphabet: `A=1, C=2, G=3, T=4, N=5`; the gap glyph `-` is preserved
/// as ASCII 45 so encoded alignment strings can carry gaps.

/// Gap glyph in encoded sequences (ASCII `-`), matching the reference.
pub const GAP: u8 = b'-';

/// Encode one ACGT(N) byte to dada2's internal code.
///
/// Returns `0` for invalid input; the reference prints a warning and writes a
/// `'\0'` (`nt2int`, `misc.cpp:61`). Callers should only pass clean sequences.
#[inline]
pub fn nt2int_byte(c: u8) -> u8 {
    match c {
        b'A' => 1,
        b'C' => 2,
        b'G' => 3,
        b'T' => 4,
        b'N' => 5,
        b'-' => b'-',
        _ => 0,
    }
}

/// Decode one internal code back to ACGT(N)/`-`. Unknown codes map to `0`.
#[inline]
pub fn int2nt_byte(c: u8) -> u8 {
    match c {
        1 => b'A',
        2 => b'C',
        3 => b'G',
        4 => b'T',
        5 => b'N',
        b'-' => b'-',
        _ => 0,
    }
}

/// Encode an ACGT(N) sequence into internal codes.
pub fn nt2int(seq: &[u8]) -> Vec<u8> {
    seq.iter().map(|&c| nt2int_byte(c)).collect()
}

/// Decode an internal-code sequence back to ACGT(N)/`-`.
pub fn int2nt(iseq: &[u8]) -> Vec<u8> {
    iseq.iter().map(|&c| int2nt_byte(c)).collect()
}

/// Round a floating-point quality to a Phred byte the way the reference does:
/// `(uint8_t) round(x)` (`containers.cpp:34`).
///
/// C `round()` rounds half away from zero, which is exactly `f64::round()`. The
/// subsequent `as u8` saturates in Rust (vs. C truncation), but Phred qualities
/// are in `0..=93`, so the two agree over the entire valid range.
#[inline]
pub fn round_qual(q: f64) -> u8 {
    q.round() as u8
}

/// Reverse complement of an ACGT(N) sequence (`rc`, `misc.R:272`).
///
/// The reference is fully IUPAC-aware (`Biostrings::reverseComplement`), since
/// `rc()` is a general-purpose exported utility; this port only handles
/// A/C/G/T/N (passing anything else through unchanged), which is exactly what
/// dada2's own denoised sequences are ever made of — `dada_uniques` enforces
/// ACGT-only input (`C_isACGT`), so no ambiguity code can appear in a cluster's
/// representative sequence, which is the only thing this port's callers
/// (`io::filter_pairs`'s `rm.phix`, `merge::merge_pairs`) reverse-complement.
pub fn rc(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

/* -------------------------------------------------------------------------
Kmer vectors and distances (kmers.cpp)
------------------------------------------------------------------------- */

/// These are the scalar ports (equivalent to the reference with `SSE=0`).
///
/// Sequences are internal-encoded ACGT (`1..=4`); the reference kmer code
/// rejects anything else (`assign_kmer`, `kmers.cpp:225`), so callers must
/// strip N first.

/// Number of distinct kmers for size `k` (i.e. `4^k`).
#[inline]
pub fn n_kmers(k: usize) -> usize {
    1usize << (2 * k)
}

fn check_seq(seq: &[u8]) {
    assert!(
        !seq.is_empty() && seq.len() < 9999,
        "Unexpected sequence length."
    );
    debug_assert!(!seq.contains(&GAP), "kmers require a gapless sequence");
}

/// Count-vector of kmers over an internal-encoded ACGT sequence.
///
/// Panics on non-ACGT nucleotides or invalid `k` (3..=8), matching the
/// reference's `Rcpp::stop` guards.
pub fn assign_kmer(seq: &[u8], k: usize) -> Vec<u16> {
    check_seq(seq);
    let len = seq.len();
    assert!(k < len && (3..=8).contains(&k), "Invalid kmer-size.");
    let mut kvec = vec![0u16; n_kmers(k)];
    let klen = len - k + 1;
    for i in 0..klen {
        let mut kmer = 0usize;
        for j in i..i + k {
            let nti = seq[j] as i32 - 1; // 1..4 -> 0..3
            assert!((0..=3).contains(&nti), "Unexpected nucleotide.");
            kmer = 4 * kmer + nti as usize;
        }
        kvec[kmer] += 1;
    }
    kvec
}

/// Ordered kmers (one per starting position), used by the gapless screen.
///
/// Panics on non-ACGT nucleotides or invalid `k` (1..=8).
pub fn assign_kmer_order(seq: &[u8], k: usize) -> Vec<u16> {
    check_seq(seq);
    let len = seq.len();
    assert!(k < len && (1..=8).contains(&k), "Invalid kmer-size.");
    let klen = len - k + 1;
    let mut kord = vec![0u16; klen];
    for i in 0..klen {
        let mut kmer = 0usize;
        for j in i..i + k {
            let nti = seq[j] as i32 - 1;
            assert!((0..=3).contains(&nti), "Unexpected nucleotide.");
            kmer = 4 * kmer + nti as usize;
        }
        kord[i] = kmer as u16;
    }
    kord
}

/// Count-based kmer distance: `1 - sum(min(kv1, kv2)) / (min(len1,len2) - k + 1)`.
///
/// The reference accumulates the numerator in a `uint16_t` (`kmers.cpp:16`), so
/// we mirror that with `wrapping_add` — for sequences shorter than ~65k this
/// never actually wraps, but the arithmetic stays bit-identical either way.
pub fn kmer_dist(kv1: &[u16], len1: usize, kv2: &[u16], len2: usize, k: usize) -> f64 {
    let mut dotsum: u16 = 0;
    for i in 0..kv1.len() {
        dotsum = dotsum.wrapping_add(kv1[i].min(kv2[i]));
    }
    let denom = len1.min(len2) as f64 - k as f64 + 1.0;
    1.0 - (dotsum as f64) / denom
}

/// Ordered-kmer (gapless) distance. Returns `-1.0` when the sequences differ in
/// length (`kord_dist`, `kmers.cpp:107`).
pub fn kord_dist(kord1: &[u16], len1: usize, kord2: &[u16], len2: usize, k: usize) -> f64 {
    if len1 != len2 {
        return -1.0;
    }
    let klen = len1 - k + 1;
    let mut dotsum: u16 = 0;
    for i in 0..klen {
        if kord1[i] == kord2[i] {
            dotsum = dotsum.wrapping_add(1);
        }
    }
    let denom = len1.min(len2) as f64 - k as f64 + 1.0;
    1.0 - (dotsum as f64) / denom
}

/* -------------------------------------------------------------------------
Clustering containers (containers.cpp)
------------------------------------------------------------------------- */

/// Kmer size used throughout the clustering engine (`KMER_SIZE`, `dada.h:27`).
pub const KMER_SIZE: usize = 5;

/// Records a raw's alignment to a cluster center: which cluster (`bi`), which
/// raw (`raw`), the resulting `lambda`, and substitution count (`hamming`)
/// (`Comparison`, `dada.h:42-47`).
#[derive(Clone, Copy, Debug)]
pub struct Comparison {
    pub bi: usize,
    pub raw: usize,
    pub lambda: f64,
    pub hamming: u32,
}

/// A unique input sequence together with its abundance and (optional) qualities.
///
/// The sequence is stored internal-encoded (`A=1..T=4`, `N=5`). Qualities are
/// rounded to `u8` on construction exactly as `raw_new` does (`containers.cpp:34`).
#[derive(Clone, Debug)]
pub struct Raw {
    /// Internal-encoded sequence (1..=5).
    pub seq: Vec<u8>,
    /// Per-position rounded Phred qualities, or `None` if unavailable.
    pub qual: Option<Vec<u8>>,
    /// Number of reads of this unique sequence.
    pub reads: u32,
    /// Prior evidence that this sequence exists.
    pub prior: bool,

    /// Kmer count vector, precomputed once when `use_kmers` is requested
    /// (`assign_kmer`; `None` mirrors the reference's `raw->kmer = NULL`).
    pub kmer: Option<Vec<u16>>,
    /// Ordered kmer vector for the gapless screen, precomputed alongside `kmer`.
    pub kord: Option<Vec<u16>>,

    /// This raw's comparison to its current cluster's center. `None` before
    /// the first `b_compare` pass has run — the reference leaves this
    /// genuinely uninitialized (`malloc`, not `calloc`) and relies on the
    /// invariant that every raw's first-ever comparison (cluster 0, called
    /// with `kdist_cutoff=1.0`) always populates it before anything reads it;
    /// `Option` makes that invariant an explicit, checkable fact instead of
    /// relying on undefined behavior happening to work out.
    pub comp: Option<Comparison>,
    /// Best expected-reads value seen so far across all cluster comparisons;
    /// gates whether a new comparison is even worth storing (`E_minmax`,
    /// init `-999.0`, `containers.cpp:39`).
    pub e_minmax: f64,
    /// Greedy mode: once true, this raw is excluded from further realignment
    /// (`lock`, `containers.cpp:40`).
    pub lock: bool,
    /// Whether this raw is corrected to its cluster's center in final output
    /// (`correct`, `containers.cpp:41`).
    pub correct: bool,
    /// This raw's current abundance p-value (`p`, updated by `b_p_update`).
    pub p: f64,
    /// This raw's position in `B::raws` (mirrors `raw->index`).
    pub index: usize,
}

impl Raw {
    /// Construct a `Raw` from an internal-encoded sequence and optional raw
    /// (unrounded) qualities. Qualities are rounded like `raw_new`. `index`
    /// must be this raw's eventual position in `B::raws` (`raw->index`).
    pub fn new(seq: Vec<u8>, qual: Option<Vec<f64>>, reads: u32, prior: bool, index: usize) -> Raw {
        let qual = qual.map(|q| q.iter().map(|&x| round_qual(x)).collect());
        Raw {
            seq,
            qual,
            reads,
            prior,
            kmer: None,
            kord: None,
            comp: None,
            e_minmax: -999.0,
            lock: false,
            correct: true,
            p: 0.0,
            index,
        }
    }

    /// Sequence length.
    #[inline]
    pub fn length(&self) -> usize {
        self.seq.len()
    }

    /// Precompute `kmer` (and, if `gapless`, `kord`) vectors (`dada_uniques`'s
    /// precompute step, `Rmain.cpp:122-155` — done once per raw up front,
    /// reused across every pairwise comparison).
    pub fn compute_kmers(&mut self, gapless: bool) {
        self.kmer = Some(assign_kmer(&self.seq, KMER_SIZE));
        if gapless {
            self.kord = Some(assign_kmer_order(&self.seq, KMER_SIZE));
        }
    }

    /// This raw's `comp`, panicking if read before the invariant guarantees
    /// it's set (see the field doc on [`Raw::comp`]).
    #[inline]
    pub fn comp(&self) -> &Comparison {
        self.comp
            .as_ref()
            .expect("Raw::comp read before the first b_compare(bi=0) pass set it")
    }
}

/// One cluster: a representative center raw plus its member raws
/// (`Bi`, `dada.h:82-105`).
#[derive(Clone, Debug)]
pub struct Bi {
    /// Indices into `B::raws`. **Invariant: `raws[0]` is always the center**
    /// (see the module doc). `bi_add_raw`/`bi_pop_raw` (in `dada.rs`)
    /// preserve it by construction (append-only add, swap-remove that never
    /// targets index 0).
    pub raws: Vec<usize>,
    /// Total reads across all member raws (`reads`).
    pub reads: u64,
    /// Self-production lambda: the center's lambda against itself (`self`).
    pub self_lambda: f64,
    /// Set whenever membership changes; gates `b_p_update`'s p-value
    /// recompute (`update_e`).
    pub update_e: bool,
    /// Set once at creation; gates the one-time greedy lock check in
    /// `b_p_update` (`check_locks`).
    pub check_locks: bool,
    /// Comparisons of raws to this cluster's center that were "potentially
    /// useful" (passed the `E_minmax` gate in `b_compare`) (`comp`).
    pub comp: Vec<Comparison>,
    /// How this cluster was created: `'I'`nitial, `'A'`bundance p-value,
    /// `'P'`rior p-value (`birth_type`).
    pub birth_type: char,
    /// Cluster this was budded from, or `None` for the initial cluster
    /// (`birth_from`).
    pub birth_from: Option<usize>,
    pub birth_pval: f64,
    pub birth_fold: f64,
    pub birth_e: f64,
    /// The budded raw's comparison to its origin cluster at the moment of
    /// budding, or `None` for the initial cluster (`birth_comp`).
    pub birth_comp: Option<Comparison>,
}

impl Bi {
    /// Index of this cluster's center raw (`bi->center->index`).
    #[inline]
    pub fn center_idx(&self) -> usize {
        self.raws[0]
    }

    #[inline]
    pub fn nraw(&self) -> usize {
        self.raws.len()
    }
}

/// The full partition: all raws plus the current set of clusters
/// (`B`, `dada.h:108-123`).
#[derive(Clone, Debug)]
pub struct B {
    pub raws: Vec<Raw>,
    pub bis: Vec<Bi>,
    /// Total reads across every raw — constant for the life of a `B` (reads
    /// only move between clusters, never created/destroyed) (`reads`).
    pub total_reads: u64,
    pub omega_a: f64,
    pub omega_p: f64,
    pub use_quals: bool,
    pub nalign: u64,
    pub nshroud: u64,
}

impl B {
    #[inline]
    pub fn nraw(&self) -> usize {
        self.raws.len()
    }
    #[inline]
    pub fn nclust(&self) -> usize {
        self.bis.len()
    }
}

/* -------------------------------------------------------------------------
Bi housekeeping (`containers.cpp`'s "CONTAINER HOUSEKEEPING" section).
Free functions rather than `Bi` methods where they need `&mut [Raw]`
alongside `&mut Bi`, to sidestep borrowing both out of the same `B` at once.
------------------------------------------------------------------------- */

/// Append a raw to a cluster, updating its read total (`bi_add_raw`,
/// `containers.cpp:150`).
pub fn bi_add_raw(bi: &mut Bi, raw_idx: usize, raw_reads: u32) {
    bi.raws.push(raw_idx);
    bi.reads += raw_reads as u64;
    bi.update_e = true;
}

/// Remove the raw at position `r` via swap-with-last (`bi_pop_raw`,
/// `containers.cpp:183`) — this is exactly `Vec::swap_remove`'s semantics,
/// which is why it's safe for callers to keep the center at position 0 (see
/// `dada.rs`'s module doc): swap-remove only ever touches position `r`
/// and the last position, never position 0 unless `r == 0` itself, which
/// callers must never do to a center.
pub fn bi_pop_raw(bi: &mut Bi, r: usize, raw_reads: u32) -> usize {
    let popped = bi.raws.swap_remove(r);
    bi.reads -= raw_reads as u64;
    bi.update_e = true;
    popped
}

/// Recompute a cluster's read total from scratch and flag `update_e` if it
/// changed (`bi_census`, `containers.cpp:355`) — a consistency check, not
/// load-bearing (the incremental `+=`/`-=` in add/pop already keep `reads`
/// correct); ported for completeness since `b_init` calls it once.
pub fn bi_census(bi: &mut Bi, raws: &[Raw]) {
    let mut reads = 0u64;
    for &idx in &bi.raws {
        reads += raws[idx].reads as u64;
    }
    if reads != bi.reads {
        bi.update_e = true;
    }
    bi.reads = reads;
}

/// Pick the most-abundant raw in `bi` as its center and unlock every raw
/// currently in it (`bi_assign_center`, `containers.cpp:371`).
///
/// The reference just sets a `center` pointer, wherever that raw physically
/// sits in `bi->raw[]`. This port instead requires the center to already be
/// at `bi.raws[0]` and asserts it — see the module doc on the
/// `Bi::raws[0] == center` invariant for why that's the faithful translation,
/// not a stricter one: the reference relies on exactly this holding (via
/// pre-sorted input for the initial cluster, and single-raw creation for
/// budded ones), it just never checks it.
pub fn bi_assign_center(bi: &mut Bi, raws: &mut [Raw]) {
    let mut max_reads = 0u32;
    let mut center_idx: Option<usize> = None;
    for &idx in &bi.raws {
        raws[idx].lock = false;
        if raws[idx].reads > max_reads {
            center_idx = Some(idx);
            max_reads = raws[idx].reads;
        }
    }
    if let Some(c) = center_idx {
        assert_eq!(
            bi.raws[0], c,
            "bi_assign_center invariant violated: the most-abundant raw ({c}) is not at \
             position 0 (found raw {} there instead) — input raws must be pre-sorted by \
             abundance descending, matching dada2's dereplication convention",
            bi.raws[0]
        );
    }
    bi.check_locks = true;
}
