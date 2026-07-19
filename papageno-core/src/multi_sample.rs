//! Building a sample-by-sequence table from denoised samples, matching
//! `makeSequenceTable` (`multiSample.R:31`). Pure bookkeeping — no algorithm
//! to port beyond `getUniques`' duplicate-sequence collapsing
//! (`misc.R:33-59`, summed by exact sequence).

use crate::align::{build_score, nwalign_endsfree};
use crate::merge::eval_pair;
use crate::sequence::{int2nt, nt2int};
use std::collections::BTreeMap;

/// A sample-by-sequence observation matrix (`makeSequenceTable`'s return —
/// "analogous to an OTU table", `multiSample.R:32`).
#[derive(Clone, Debug)]
pub struct SequenceTable {
    /// Column order matches `orderBy` (abundance-descending by default).
    pub sequences: Vec<Vec<u8>>,
    /// `counts[sample_idx][sequence_idx]`.
    pub counts: Vec<Vec<u32>>,
}

/// How to order the output table's columns (`orderBy`, `multiSample.R:12-14`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OrderBy {
    /// Total abundance across samples, descending (the reference default).
    Abundance,
    /// Number of samples the sequence appears in, descending.
    NSamples,
    /// Input encounter order (the reference's `orderBy=NULL`).
    None,
}

/// Collapse duplicate sequences within one sample by summing their abundance
/// (`getUniques`'s `tapply(unqs, names(unqs), sum)`, `misc.R:52-56`) —
/// `mergePairs` can genuinely produce duplicate merged sequences from
/// distinct `(forward, reverse)` cluster pairings (the reference's own
/// `message("Duplicate sequences in merged output.")` acknowledges this).
///
/// Uses a `BTreeMap` (lexically sorted) to match `tapply`'s own behavior,
/// which groups by the *sorted* factor levels of `names(unqs)`. **Known,
/// minor fidelity gap**: the reference only invokes `tapply` (hence only
/// sorts) when a sample actually *has* duplicates — a sample with none keeps
/// its original encounter order. Since the default `orderBy="abundance"`
/// fully re-sorts the final table by total abundance anyway, this only
/// affects tie-break order among equally-abundant sequences, not the
/// abundances/membership themselves.
fn collapse_duplicates(sample: &[(Vec<u8>, u32)]) -> BTreeMap<Vec<u8>, u32> {
    let mut m = BTreeMap::new();
    for (seq, ab) in sample {
        *m.entry(seq.clone()).or_insert(0) += ab;
    }
    m
}

/// Build a sequence table from a list of samples, each a set of
/// `(sequence, abundance)` uniques — e.g. one sample's accepted
/// [`crate::merge::MergedPair`]s, or a `dada_uniques` run's denoised
/// sequences directly (`makeSequenceTable`, `multiSample.R:31`).
pub fn make_sequence_table(samples: &[Vec<(Vec<u8>, u32)>], order_by: OrderBy) -> SequenceTable {
    let collapsed: Vec<BTreeMap<Vec<u8>, u32>> =
        samples.iter().map(|s| collapse_duplicates(s)).collect();

    // Union of sequences, in first-encountered order across samples (matches
    // `unique(do.call(c, lapply(unqs, names)))`'s encounter order).
    let mut seen = std::collections::HashSet::new();
    let mut sequences: Vec<Vec<u8>> = Vec::new();
    for sample in &collapsed {
        for seq in sample.keys() {
            if seen.insert(seq.clone()) {
                sequences.push(seq.clone());
            }
        }
    }

    let mut counts: Vec<Vec<u32>> = collapsed
        .iter()
        .map(|sample| {
            sequences
                .iter()
                .map(|seq| sample.get(seq).copied().unwrap_or(0))
                .collect()
        })
        .collect();

    match order_by {
        OrderBy::None => {}
        OrderBy::Abundance => {
            (sequences, counts) = reorder_by(&sequences, &counts, |i| {
                counts.iter().map(|row| row[i]).sum()
            });
        }
        OrderBy::NSamples => {
            (sequences, counts) = reorder_by(&sequences, &counts, |i| {
                counts.iter().filter(|row| row[i] > 0).count() as u32
            });
        }
    }

    SequenceTable { sequences, counts }
}

/// Collapse duplicate-sequence columns by summing their counts, keeping each
/// sequence's first-occurring column position (`collapseNoMismatch`'s own
/// dedup preamble, `multiSample.R:105-114` — `duplicated(colnames(seqtab))`).
/// A no-op for any table built by [`make_sequence_table`] (whose columns are
/// already a set), but `collapse_no_mismatch` accepts arbitrary tables, same
/// as the reference.
fn dedup_columns(table: &SequenceTable) -> SequenceTable {
    let n_samples = table.counts.len();
    let mut first_pos: std::collections::HashMap<&[u8], usize> = std::collections::HashMap::new();
    let mut sequences: Vec<Vec<u8>> = Vec::new();
    let mut counts: Vec<Vec<u32>> = vec![Vec::new(); n_samples];
    for i in 0..table.sequences.len() {
        let seq = table.sequences[i].as_slice();
        if let Some(&pos) = first_pos.get(seq) {
            for s in 0..n_samples {
                counts[s][pos] += table.counts[s][i];
            }
        } else {
            first_pos.insert(seq, sequences.len());
            sequences.push(seq.to_vec());
            for s in 0..n_samples {
                counts[s].push(table.counts[s][i]);
            }
        }
    }
    SequenceTable { sequences, counts }
}

/// `grepl(needle, haystack, fixed=TRUE)` — literal substring containment (an
/// empty needle matches everywhere, as in R).
fn contains_subseq(haystack: &[u8], needle: &[u8]) -> bool {
    if needle.is_empty() {
        return true;
    }
    if needle.len() > haystack.len() {
        return false;
    }
    haystack.windows(needle.len()).any(|w| w == needle)
}

/// Sort column indices `0..counts[0].len()` by a per-column key, descending
/// and stable (R's `order(..., decreasing=TRUE)` is stable), returning the
/// reordered `(sequences, counts)`.
fn reorder_by(
    sequences: &[Vec<u8>],
    counts: &[Vec<u32>],
    key: impl Fn(usize) -> u32,
) -> (Vec<Vec<u8>>, Vec<Vec<u32>>) {
    let mut idx: Vec<usize> = (0..sequences.len()).collect();
    idx.sort_by(|&a, &b| key(b).cmp(&key(a)));
    let sequences = idx.iter().map(|&i| sequences[i].clone()).collect();
    let counts = counts
        .iter()
        .map(|row| idx.iter().map(|&i| row[i]).collect())
        .collect();
    (sequences, counts)
}

/// Combine sequences that are identical up to shifts and/or length —
/// i.e. that align with zero mismatches or internal indels once free
/// terminal end-gaps are ignored — into their most abundant match
/// (`collapseNoMismatch`, `multiSample.R:104`, `verbose=FALSE`).
/// "Greedy 100% OTU clustering with end-gapping ignored," per the
/// reference's own description.
///
/// If `identical_only`, only the exact-duplicate-column dedup runs (matching
/// the reference's early return at `multiSample.R:115` — notably *before*
/// any `order_by` reordering is applied, so the output keeps the input's
/// original column order in that case).
///
/// Otherwise: sequences are visited in total-abundance-descending order.
/// Each one joins the first (i.e. most abundant) already-kept sequence with
/// which it 0-mismatch/0-indel-aligns, or else becomes a new kept sequence
/// itself. Before the alignment (`nwhamming`, using the reference's own
/// `nwalign` defaults: `MATCH=5`, `MISMATCH=-4`, `GAP_PENALTY=-8`, ends-free,
/// unbanded per `collapseNoMismatch`'s own `band=-1` default), the reference
/// prescreens with a literal substring check (`grepl(..., fixed=TRUE)`,
/// `multiSample.R:130-131`): skip the (costly) alignment unless one
/// sequence's first `min_overlap` bases occur verbatim somewhere in the
/// other. Any true 0-mismatch/0-indel ends-free overlap of at least
/// `min_overlap` bases satisfies this, so it's a correctness-preserving
/// optimization, not just a performance one — it must be replicated exactly.
///
/// **Reference quirk, faithfully reproduced**: after the nominal `order_by`
/// step, the reference unconditionally re-sorts its output by abundance
/// descending as its literal last line (`multiSample.R:156`) — regardless of
/// what `order_by` was. In the actual reference this silently overrides
/// `orderBy="nsamples"` (and `orderBy=NULL`) — a real, observable behavior
/// (not a bug introduced here) that this port reproduces rather than "fixes".
pub fn collapse_no_mismatch(
    table: &SequenceTable,
    min_overlap: usize,
    order_by: OrderBy,
    identical_only: bool,
) -> SequenceTable {
    let table = dedup_columns(table);
    if identical_only {
        return table;
    }

    let n_samples = table.counts.len();
    let n_seqs = table.sequences.len();

    // Greedy processing order: total abundance descending, stable (ties keep
    // the deduped table's original column order) — `sort(getUniques(seqtab),
    // decreasing=TRUE)`.
    let total: Vec<u32> = (0..n_seqs)
        .map(|i| table.counts.iter().map(|row| row[i]).sum())
        .collect();
    let mut order: Vec<usize> = (0..n_seqs).collect();
    order.sort_by(|&a, &b| total[b].cmp(&total[a]));

    const MATCH: i32 = 5;
    const MISMATCH: i32 = -4;
    const GAP: i32 = -8;
    let score = build_score(MATCH, MISMATCH);

    let mut kept: Vec<usize> = Vec::new(); // original column indices, in the order each was first kept
                                           // Indexed by ORIGINAL column position, matching the reference's
                                           // `collapsed` matrix, which keeps input ordering until the final
                                           // `%in% seqs.out` subsetting step.
    let mut merged_counts: Vec<Vec<u32>> = vec![vec![0u32; n_seqs]; n_samples];

    for &qi in &order {
        let query = &table.sequences[qi];
        let prefix_q = &query[..min_overlap.min(query.len())];
        let mut joined = false;
        for &ri in &kept {
            let refseq = &table.sequences[ri];
            let prefix_r = &refseq[..min_overlap.min(refseq.len())];
            if !(contains_subseq(refseq, prefix_q) || contains_subseq(query, prefix_r)) {
                continue;
            }
            // `nwhamming(query, ref, ...)` — argument order matches the
            // reference; the ends-free score matrix is symmetric enough that
            // this only matters for tie-breaking among multiple *equally*
            // optimal alignments, never for whether a true 0-mismatch/0-indel
            // alignment (which is strictly optimal whenever one exists) is
            // found at all.
            let q_enc = nt2int(query);
            let r_enc = nt2int(refseq);
            let (al_q, al_r) = nwalign_endsfree(&q_enc, &r_enc, &score, GAP, -1);
            let eval = eval_pair(&int2nt(&al_q), &int2nt(&al_r));
            if eval.mismatches + eval.indels == 0 {
                for s in 0..n_samples {
                    merged_counts[s][ri] += table.counts[s][qi];
                }
                joined = true;
                break;
            }
        }
        if !joined {
            for s in 0..n_samples {
                merged_counts[s][qi] = table.counts[s][qi];
            }
            kept.push(qi);
        }
    }

    // `collapsed[, colnames(collapsed) %in% seqs.out, drop=FALSE]` — filters
    // to kept columns while preserving the (deduped) table's ORIGINAL column
    // order, not the abundance-descending processing order.
    let mut kept_sorted = kept;
    kept_sorted.sort_unstable();
    let mut sequences: Vec<Vec<u8>> = kept_sorted
        .iter()
        .map(|&i| table.sequences[i].clone())
        .collect();
    let mut counts: Vec<Vec<u32>> = (0..n_samples)
        .map(|s| kept_sorted.iter().map(|&i| merged_counts[s][i]).collect())
        .collect();

    // Nominal `orderBy` step.
    match order_by {
        OrderBy::None => {}
        OrderBy::Abundance => {
            (sequences, counts) = reorder_by(&sequences, &counts, |i| {
                counts.iter().map(|row| row[i]).sum()
            });
        }
        OrderBy::NSamples => {
            (sequences, counts) = reorder_by(&sequences, &counts, |i| {
                counts.iter().filter(|row| row[i] > 0).count() as u32
            });
        }
    }

    // The reference's own unconditional final re-sort by abundance
    // descending, regardless of `order_by` (see doc comment above).
    let (sequences, counts) = reorder_by(&sequences, &counts, |i| {
        counts.iter().map(|row| row[i]).sum()
    });

    SequenceTable { sequences, counts }
}
