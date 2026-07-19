//! Search for a good DADA2 `trunc_len` by actually running the real
//! pipeline (via the sibling `papageno-core` crate) on a subsampled dataset
//! and scoring by real per-sample read-survival statistics.
//!
//! The whole design rests on one principle: an objective function built from
//! read-count statistics never needs the denoised ASV sequences themselves.
//! See `trial.rs` for the stats-only trial evaluator, `subsample.rs` for the
//! load-once/subsample-once input side, `search.rs` for the coarse-to-fine
//! grid search, and `report.rs` for the (also purely statistical) output.
//!
//! This crate is original code (the CLI, the search algorithm, and the
//! stats-only trial evaluator), not derived from dada2, and is MIT-licensed
//! -- distinct from `papageno-core`, the vendored dada2 pipeline itself,
//! which is a translation of dada2's own copyrighted source and licensed
//! `LGPL-3.0-or-later` to match. See the workspace root `README.md`'s
//! "License" section for the full reasoning.

pub mod cli;
pub mod defaults;
pub mod report;
pub mod search;
pub mod subsample;
pub mod trial;
