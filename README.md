# papageno

papageno is a command-line tool that finds the best DADA2 `truncLen` by
running the **full DADA2 denoising pipeline** — `filterAndTrim` ->
`derepFastq` -> `learnErrors` -> `dada()` -> `mergePairs` ->
`removeBimeraDenovo`, as a self-contained Rust port (`papageno-core`) — on
subsampled data and reading the measured read-survival statistics. It does
not guess from heuristics such as entropy change-points; it decides purely
from the statistics that actually running the denoising produces.

- **Searches `truncLen` only — the forward and reverse trim positions.**
  `trimLeft` (the primer length) and `maxEE` are supplied as fixed, known
  values; only the `truncLen` combinations are explored.
- **Deterministic coarse-to-fine grid search.** A wide first pass scans the
  whole range, then a narrow second pass (single-base steps by default)
  refines around the best point. No RNG and no sampler: the same input
  always yields the same result.
- **Keeps statistics only, never ASV sequences.** Each trial is reduced to
  the per-sample integers `{input, filtered, denoisedF, denoisedR, merged,
  nonChimeric}`, and no sequence data is ever written out.
- **Fully self-contained.** Nothing outside this repository is required. The
  DADA2 pipeline itself (`papageno-core`, `src/sequence.rs` through
  `src/pipeline.rs`) is an independent Rust port of DADA2's own C++/R
  reference implementation.
- **Two crates in one Cargo workspace.** `papageno-core` (the DADA2 pipeline
  port, `LGPL-3.0-or-later`) and `papageno` (the CLI and the search
  algorithm, `MIT`). See [License](#license) for the reasoning.

## The problem this solves

The usual way to pick `truncLen` is to run the denoiser at several candidate
values and see which one lets the most reads survive — the "track reads
through the pipeline" table from the DADA2 tutorial itself (`input ->
filtered -> denoisedF -> denoisedR -> merged -> nonchim`). Doing this with
the real R DADA2 (for example, a QIIME 2 and grid search loop) is slow:
every trial round-trips through an artifact and provenance system, starts an
R engine, and re-reads and re-inflates the (already subsampled) FASTQ files
from disk — all to produce a handful of per-sample integers.

**The key insight this tool rests on is that the search objective needs only
those integers; it never needs the denoised ASV sequences themselves.** By
running the pipeline as an in-process Rust library call (already
multi-threaded and parallelized across samples), each trial skips disk I/O
entirely and reuses one in-memory dataset — read and subsampled a single
time — across every candidate.

## How the search works

1. **Load and subsample once.** Read every sample's FASTQ pair in full,
   subsample once with a seeded RNG (`--fraction`, default `0.2`), and keep
   the result in memory. No later trial re-reads a file.
2. **Search `truncLen` only.** `trimLeft` (the primer length) and `maxEE`
   are fixed inputs. For a given `trunc_len_fwd` candidate, the feasible
   range of `trunc_len_rev` follows from requiring the two reads' usable
   lengths to sum to at least the amplicon length
   (`feasible_trunc_r_range` in `search.rs`); infeasible combinations are
   dropped before they run.
3. **Evaluate each candidate for real.** Run `filterAndTrim -> derepFastq ->
   learnErrors -> dada -> mergePairs -> makeSequenceTable ->
   collapseNoMismatch -> removeBimeraDenovo` through the `papageno-core`
   pipeline modules, then immediately reduce the outcome to the per-sample
   `{input, filtered, denoisedF, denoisedR, merged, nonChimeric}` and
   discard the rest.
4. **Coarse-to-fine grid.** Scan the whole `--min-trunc`/`--max-trunc` range
   at a wide step (`--coarse-step`, default `10`), then re-search everything
   within `--refine-radius` of the best point at a narrow step
   (`--fine-step`, default `1`, meaning a single base). This is fully
   deterministic.
5. **Evaluate all candidates in parallel.** Both passes evaluate the entire
   candidate list with rayon's `par_iter()`. Each trial is itself
   nested-parallel — across samples, across `learnErrors` rounds, and across
   the raw comparisons in clustering — and all of it runs safely on one
   shared rayon global thread pool. Because `par_iter().map().collect()`
   preserves input order regardless of completion order, parallelism keeps
   exactly the same determinism as a sequential run.
6. **Write the report.** Emit the best candidate's
   `truncLen`/`trimLeft`/`maxEE` as JSON.

## Measured performance

On real data (35 samples, `--coarse-step 15 --fine-step 1 --refine-radius 5
--min-trunc 100 --max-trunc 250`, 161 candidates, on a 32-logical-core
machine), evaluating the whole candidate list in one flat rayon parallel
sweep runs about **6.3× faster** than a naive sequential implementation, at
the same recommendation and score:

| Configuration | Wall time | CPU usage | Best score |
| --- | --- | --- | --- |
| Sequential (initial implementation) | 40:09.60 | 444% | 0.9157 |
| Flat parallelism over all candidates (current) | **6:19.72** | **2687%** | 0.9157 |

## Layout

The workspace is split into two crates:

```text
papageno/                  (workspace root)
  papageno-core/           the DADA2 pipeline itself (LGPL-3.0-or-later)
    src/                   sequence, align, pvalue, errormodel, dada, io,
                           merge, multi_sample, chimera, pipeline
    tests/                 unit and edge-case tests for each pipeline module
  papageno/                the CLI and the search algorithm (MIT)
    src/                   main, cli, lib, defaults, report, search, subsample, trial
    tests/                 tests for the search algorithm itself
```

`papageno` (the CLI) depends on `papageno-core` as an ordinary library.
Build and run from the workspace root as usual.

## Build

```sh
cargo build --release
cargo test             # the full test suite (whole workspace)
```

## Usage

```sh
papageno \
  --fwd s1_R1.fastq.gz s2_R1.fastq.gz \
  --rev s1_R2.fastq.gz s2_R2.fastq.gz \
  --amplicon-length 250 \
  --primer-fwd-len 15 --primer-rev-len 15 \
  --max-ee-fwd 2 --max-ee-rev 2 \
  --fraction 0.2 \
  --min-trunc 100 --max-trunc 250 \
  --out recommended.json
```

By design the tool works with statistics only; it does not emit the sequence
table (seqtab) itself. The `trunc_len_fwd`/`trunc_len_rev` values in
`recommended.json` go straight into your own DADA2 pipeline — the R
`filterAndTrim()`/`dada()`, or any other DADA2-compatible implementation.

Pass `--fraction 1.0` to search on all reads without subsampling, which is
useful as a final confirmation before a production run. It uses the same
code path, so the reliability of the result depends only on the trade-off
between the number of search steps and the statistical cost of multiple
comparisons (see below).

### Main options

| Option | Description | Default |
| --- | --- | --- |
| `--fraction` | Fraction of read pairs to keep per sample before searching | `0.2` |
| `--min-trunc` / `--max-trunc` | `truncLen` search range | `0` / `300` |
| `--coarse-step` | Grid step of the first pass (whole-range scan), in bases | `10` |
| `--fine-step` | Grid step of the second pass (within the refinement window); `1` means a single base | `1` |
| `--refine-radius` | Half-width of the refinement window around the best point, in bases | `15` |
| `--max-consist` | Cap on `learnErrors` self-consistency rounds during the search | `5` |
| `--objective` | `non-chimeric-rate` (default) or `merged-rate` | `non-chimeric-rate` |
| `--skip-chimera` | Skip `removeBimeraDenovo` for speed (requires `--objective merged-rate`) | off |
| `--trial-log` | Path to write every evaluated candidate's per-sample breakdown (statistics only) | none |

## Tests

`papageno-core` is a Rust port of DADA2's own C++/R reference
implementation, so its tests pin down each ported module's behavior:

- `papageno-core/tests/*_edge_cases.rs`, `tests/align_*.rs`, and
  `tests/cluster_parallel.rs` — unit and edge-case suites for each DADA2
  pipeline module (alignment, clustering, the error model, k-mer distance,
  I/O, merging, chimera detection, and so on), each checking a module's
  behavior against the reference algorithm it was ported from.
- `papageno/tests/search_synthetic.rs`, `trial_synthetic.rs`,
  `cli_synthetic.rs`, `search_space_constraints.rs`, and
  `subsample_is_deterministic_and_paired.rs` — checks on the search
  algorithm itself: feasible-range derivation, end-to-end behavior on
  synthetic data, determinism, and reproducibility of the subsample.

## License

This repository mixes two licenses:

- **`papageno`** (the CLI and the search algorithm, under `papageno/`):
  **MIT**. This is original code, not derived from DADA2.
- **`papageno-core`** (the DADA2 pipeline itself, under `papageno-core/`):
  **LGPL-3.0-or-later**. It is a translation and port of DADA2's own work
  (its C++ and R source) into Rust — a derivative that must carry DADA2's
  license terms.

DADA2's own license labeling is inconsistent: the `DESCRIPTION` file says
`License: LGPL-2`, whereas the bundled `LICENSE` file is the full text of
LGPL **version 3**. The commit that added that LICENSE file, however, has
the message `"Add LICENSE file / LGPL3 as already specified elsewhere"`,
showing the maintainer intended LGPL3. Because the source carries no
per-file license headers and no explicit "or later" wording, we follow
standard practice and use `LGPL-3.0-or-later`. Each package bundles the
formal text in its own `LICENSE` file, and `papageno-core/LICENSE` is
identical to the `LICENSE` in
[benjjneb/dada2](https://github.com/benjjneb/dada2).
