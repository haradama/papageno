//! Output writers: the recommended parameters (as JSON, directly reusable as
//! a production DADA2 run's `trunc_len`/`trim_left` inputs) and, optionally,
//! the full per-trial log for diagnosis. Both are pure statistics/parameters
//! -- no sequences appear in either.

use crate::search::{Objective, TrialResult};
use anyhow::{Context, Result};
use serde::Serialize;
use std::path::Path;

#[derive(Serialize)]
pub struct StageBreakdown {
    pub mean_filtered_over_input: f64,
    pub mean_merged_over_filtered: f64,
    pub mean_non_chimeric_over_merged: f64,
}

#[derive(Serialize)]
pub struct Recommendation {
    pub paired: bool,
    pub trunc_len_fwd: usize,
    pub trunc_len_rev: usize,
    pub trim_left_fwd: usize,
    pub trim_left_rev: usize,
    pub max_ee_fwd: f64,
    pub max_ee_rev: f64,
    pub min_overlap: u32,
    pub objective: String,
    pub objective_value: f64,
    pub n_trials: usize,
    pub read_lengths: (usize, usize),
    pub stage_breakdown: StageBreakdown,
}

fn mean_ratio(
    results: &TrialResult,
    num: impl Fn(&crate::trial::SampleTrackStats) -> f64,
    den: impl Fn(&crate::trial::SampleTrackStats) -> f64,
) -> f64 {
    let ratios: Vec<f64> = results
        .per_sample
        .iter()
        .filter(|s| den(s) > 0.0)
        .map(|s| num(s) / den(s))
        .collect();
    if ratios.is_empty() {
        0.0
    } else {
        ratios.iter().sum::<f64>() / ratios.len() as f64
    }
}

pub fn build_recommendation(
    best: &TrialResult,
    paired: bool,
    trim_left_fwd: usize,
    trim_left_rev: usize,
    max_ee_fwd: f64,
    max_ee_rev: f64,
    min_overlap: u32,
    objective: Objective,
    n_trials: usize,
    read_lengths: (usize, usize),
) -> Recommendation {
    let breakdown = StageBreakdown {
        mean_filtered_over_input: mean_ratio(best, |s| s.filtered as f64, |s| s.input as f64),
        mean_merged_over_filtered: mean_ratio(best, |s| s.merged as f64, |s| s.filtered as f64),
        mean_non_chimeric_over_merged: mean_ratio(
            best,
            |s| s.non_chimeric as f64,
            |s| s.merged as f64,
        ),
    };
    Recommendation {
        paired,
        trunc_len_fwd: best.trunc_f,
        trunc_len_rev: best.trunc_r,
        trim_left_fwd,
        trim_left_rev,
        max_ee_fwd,
        max_ee_rev,
        min_overlap,
        objective: match objective {
            Objective::NonChimericRate => "non-chimeric-rate".to_string(),
            Objective::MergedRate => "merged-rate".to_string(),
        },
        objective_value: best.score,
        n_trials,
        read_lengths,
        stage_breakdown: breakdown,
    }
}

pub fn write_recommendation(path: &Path, rec: &Recommendation) -> Result<()> {
    let json = serde_json::to_string_pretty(rec).context("serializing recommendation")?;
    std::fs::write(path, json).with_context(|| format!("writing {}", path.display()))
}

/// One row of the full trial log: the candidate plus its scalar score and
/// per-sample breakdown -- still pure statistics, never sequences.
pub fn write_trial_log(path: &Path, results: &[TrialResult]) -> Result<()> {
    let json = serde_json::to_string_pretty(results).context("serializing trial log")?;
    std::fs::write(path, json).with_context(|| format!("writing {}", path.display()))
}
