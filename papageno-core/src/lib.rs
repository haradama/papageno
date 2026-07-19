//! `papageno`'s own copy of the dada2 pipeline (filter -> derep ->
//! learnErrors -> dada -> mergePairs -> makeSequenceTable ->
//! collapseNoMismatch -> removeBimeraDenovo), a self-contained,
//! regression-tested Rust port vendored here so `papageno` can build, test,
//! and run entirely on its own.
//!
//! Grouped by pipeline concern rather than 1:1 with dada2's own
//! per-reference-file module boundaries: `sequence` (encoding/kmer/
//! containers), `align` (alignment + substitution repr.), `pvalue`
//! (abundance p-values + lambda), `errormodel` (loess error-rate fitting),
//! `dada` (the clustering engine + its driver), `io` (read/dereplicate/
//! filter), `merge` (mergePairs + its evaluation primitives),
//! `multi_sample`, `chimera`, `pipeline` (the learnErrors/dada() driver,
//! orchestrating the rest).
//!
//! **License note**: this crate is a translation/port of dada2's own
//! copyrighted source (C++/R), and is licensed `LGPL-3.0-or-later` to
//! match -- see `LICENSE` in this directory and the workspace root
//! `README.md`'s "License" section for the reasoning. The sibling
//! `papageno` crate (the CLI and search algorithm built on top of this
//! library) is original code not derived from dada2, and is MIT-licensed
//! separately.

pub mod align;
pub mod chimera;
pub mod dada;
pub mod errormodel;
pub mod io;
pub mod merge;
pub mod multi_sample;
pub mod pipeline;
pub mod pvalue;
pub mod sequence;
