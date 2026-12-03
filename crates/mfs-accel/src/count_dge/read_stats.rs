use std::collections::BTreeMap;
use std::path::Path;

use anyhow::Result;
use serde::Serialize;

use crate::dge::write_json_atomic;

use super::{pass1::Coverage, CountDgeSpec};

#[derive(Debug, Serialize)]
struct ReadStatsJson {
    read_count_unit: String,
    read_stats: BTreeMap<String, BTreeMap<String, u64>>,
    coverage_umi: Vec<f64>,
    coverage_int: Vec<f64>,
    coverage_umi_reads: u64,
    coverage_internal_reads: u64,
    coverage_umi_sample_fraction: f64,
    coverage_internal_sample_fraction: f64,
    coverage_sample_seed: i64,
    coverage_target_reads: u64,
}

pub(super) fn write_read_stats(
    stats_root: &Path,
    spec: &CountDgeSpec,
    total_read_stats: BTreeMap<String, BTreeMap<String, u64>>,
    coverage: Vec<Coverage>,
) -> Result<()> {
    let mut umi = Coverage::new(0.0);
    let mut internal = Coverage::new(0.0);
    for (input, source) in spec.inputs.iter().zip(coverage) {
        let dest = match input.source_label.as_str() {
            "UMI" => &mut umi,
            "Internal" => &mut internal,
            _ => continue,
        };
        for (bin, value) in dest.bins.iter_mut().zip(source.bins) {
            *bin += value;
        }
        dest.reads += source.reads;
        dest.fraction = source.fraction;
    }

    let read_stats_payload = ReadStatsJson {
        read_count_unit: spec.read_count_unit.clone(),
        read_stats: total_read_stats,
        coverage_umi: umi.bins.to_vec(),
        coverage_int: internal.bins.to_vec(),
        coverage_umi_reads: umi.reads,
        coverage_internal_reads: internal.reads,
        coverage_umi_sample_fraction: umi.fraction,
        coverage_internal_sample_fraction: internal.fraction,
        coverage_sample_seed: spec.coverage_sample_seed,
        coverage_target_reads: spec.coverage_target_reads,
    };
    write_json_atomic(
        &stats_root.join(format!("{}.read_stats.json", spec.project)),
        &read_stats_payload,
    )
}
