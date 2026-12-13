use std::fs;
use std::path::PathBuf;

use anyhow::{Context, Result};
use clap::Args;
use rayon::prelude::*;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::Record;
use rustc_hash::FxHashMap;
use serde::Deserialize;

mod bam_output;
mod clustering;
mod output;
mod partition;
mod pass1;
#[cfg(test)]
mod tests;
mod umi;

#[cfg(test)]
use bam_output::build_ub_slice_paths;
pub(crate) use bam_output::unique_run_token;
use bam_output::write_ub_bam_parallel;
pub(crate) use clustering::{cluster_barcodes, BarcodePass1Data, ClusteredUmis};
pub(crate) use output::{
    summarize_exon_intron, write_json_atomic, write_sparse_matrix,
    write_sparse_matrix_with_additional, CellMatrixStats,
};
use partition::partition_contiguous_tids;
use pass1::{count_indexed_bam, Pass1Counts};
pub(crate) use umi::{cluster_umis, CorrectionMap, UmiKey};

#[derive(Args, Debug, Clone)]
pub struct DgeArgs {
    /// JSON spec describing input BAM, reference barcodes/genes, and output paths
    #[arg(long)]
    pub spec: PathBuf,
}

#[derive(Debug, Deserialize)]
struct DgeSpec {
    input_bam: PathBuf,
    out_dir: PathBuf,
    project: String,
    barcodes: Vec<String>,
    genes: Vec<[String; 2]>,
    ham_dist: usize,
    count_introns: bool,
    collect_global_umis: bool,
    read_count_unit: String,
    out_ub_bam: Option<PathBuf>,
    #[serde(default = "default_samtools")]
    samtools_exec: String,
    tmp_root: Option<PathBuf>,
    #[serde(default = "default_threads")]
    threads: usize,
}

fn default_samtools() -> String {
    "samtools".to_string()
}

fn default_threads() -> usize {
    1
}

fn aux_str<'a>(record: &'a Record, tag: &[u8; 2]) -> Option<&'a str> {
    match record.aux(tag) {
        Ok(Aux::String(val)) => Some(val),
        _ => None,
    }
}

pub fn run(args: DgeArgs) -> Result<()> {
    let spec_text = fs::read_to_string(&args.spec)
        .with_context(|| format!("Failed to read DGE spec {}", args.spec.display()))?;
    let spec: DgeSpec = serde_json::from_str(&spec_text)
        .with_context(|| format!("Failed to parse DGE spec {}", args.spec.display()))?;

    let threads = spec.threads.max(1);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .context("Failed to create rayon thread pool")?;

    let bc_to_idx: FxHashMap<String, usize> = spec
        .barcodes
        .iter()
        .enumerate()
        .map(|(i, bc)| (bc.clone(), i))
        .collect();
    let gene_to_idx: FxHashMap<String, usize> = spec
        .genes
        .iter()
        .enumerate()
        .map(|(i, g)| (g[0].clone(), i))
        .collect();

    let Pass1Counts {
        tids_with_loads,
        read_exon,
        read_intron,
        read_inex,
        per_bc_pass1,
    } = count_indexed_bam(&spec, &pool, threads, &bc_to_idx, &gene_to_idx)?;

    let ClusteredUmis {
        umi_exon_counts,
        umi_intron_counts,
        umi_inex_counts,
        correction_map,
        global_umi_freq,
        gene_umi_freq,
    } = cluster_barcodes(
        &pool,
        per_bc_pass1,
        spec.ham_dist,
        spec.collect_global_umis,
        spec.ham_dist > 0 && spec.out_ub_bam.is_some(),
    );

    let stats_root = spec.out_dir.join("stats");
    if spec.collect_global_umis {
        write_json_atomic(
            &stats_root.join(format!("{}.saturation_dist.json", spec.project)),
            &global_umi_freq,
        )?;
        write_json_atomic(
            &stats_root.join(format!("{}.gene_saturation_dist.json", spec.project)),
            &gene_umi_freq,
        )?;
    }

    let expression_root = spec.out_dir.join("expression");
    type MatrixCountTable = FxHashMap<usize, FxHashMap<usize, u64>>;
    let mut matrix_jobs: Vec<(&MatrixCountTable, String)> = vec![
        (&umi_exon_counts, format!("{}.exon.umi", spec.project)),
        (&read_exon, format!("{}.exon.read", spec.project)),
    ];
    if spec.count_introns {
        matrix_jobs.push((&umi_intron_counts, format!("{}.intron.umi", spec.project)));
        matrix_jobs.push((&umi_inex_counts, format!("{}.inex.umi", spec.project)));
        matrix_jobs.push((&read_intron, format!("{}.intron.read", spec.project)));
        matrix_jobs.push((&read_inex, format!("{}.inex.read", spec.project)));
    }
    pool.install(|| {
        matrix_jobs
            .par_iter()
            .try_for_each(|(counts, subdir_name)| {
                write_sparse_matrix(
                    counts,
                    &spec.genes,
                    &spec.barcodes,
                    &expression_root,
                    subdir_name,
                )
            })
    })?;

    let cell_stats = CellMatrixStats {
        schema_version: 1,
        read_count_unit: spec.read_count_unit,
        umi: summarize_exon_intron(&umi_exon_counts, &umi_intron_counts, &spec.barcodes),
        read: summarize_exon_intron(&read_exon, &read_intron, &spec.barcodes),
    };
    write_json_atomic(
        &stats_root.join(format!("{}.cell_matrix_stats.json", spec.project)),
        &cell_stats,
    )?;

    if let Some(ref out_ub) = spec.out_ub_bam {
        pool.install(|| {
            write_ub_bam_parallel(
                &spec.input_bam,
                out_ub,
                &tids_with_loads,
                &bc_to_idx,
                &gene_to_idx,
                &correction_map,
                spec.ham_dist,
                &spec.samtools_exec,
                spec.tmp_root.as_deref(),
                threads,
            )
        })?;
    }

    Ok(())
}
