use std::fs;
use std::num::NonZeroUsize;
use std::path::PathBuf;

use anyhow::{bail, Context, Result};
use clap::Args;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::Deserialize;

use crate::dge::{
    cluster_barcodes, summarize_exon_intron, write_json_atomic,
    write_sparse_matrix_with_additional, CellMatrixStats, ClusteredUmis,
};
use crate::fc_postprocess::{load_gtf_data, GeneBodyModels};

mod aggregation;
mod annotation;
mod bam_output;
mod fragment;
mod pass1;
mod read_stats;
mod sort_space;
#[cfg(test)]
mod tests;
mod writeback;
mod writeback_timing;

use aggregation::{merge_input_counts, MergedCounts};
use annotation::{build_tid_interval_table, load_saf_intervals, load_star_bam_header};
use bam_output::write_final_tagged_bam;
use pass1::{run_input_pass1, InputPass1State};
use read_stats::write_read_stats;

#[derive(Args, Debug, Clone)]
pub struct CountDgeArgs {
    /// JSON spec for STAR BAMs and outputs (supports sort_space_check, ordered_parallel_counting, defer_coverage_sampling, reference_dictionary_validation, auto_sort_limit_mb and bam_sort_memory_mb/bam_sort_threads)
    #[arg(long)]
    pub spec: PathBuf,
}

#[derive(Debug, Deserialize)]
struct InputBamSpec {
    bam: PathBuf,
    source_label: String,
    strand_mode: i32,
    #[serde(default = "default_cov_fraction")]
    coverage_sample_fraction: f64,
}

#[derive(Debug, Deserialize)]
struct CountDgeSpec {
    inputs: Vec<InputBamSpec>,
    exon_saf: PathBuf,
    intron_saf: Option<PathBuf>,
    gtf: Option<PathBuf>,
    #[serde(default)]
    gene_names_in_spec: bool,
    out_dir: PathBuf,
    project: String,
    barcodes: Vec<String>,
    genes: Vec<[String; 2]>,
    ham_dist: usize,
    count_introns: bool,
    collect_global_umis: bool,
    collect_coverage: bool,
    coverage_sample_seed: i64,
    #[serde(default)]
    coverage_target_reads: u64,
    #[serde(default)]
    defer_coverage_sampling: bool,
    read_count_unit: String,
    #[serde(default = "default_read_layout")]
    read_layout: String,
    #[serde(default)]
    fraction_overlap: f64,
    #[serde(default)]
    allow_multi_overlap: bool,
    #[serde(default)]
    prefiltered_unused_bc_reads: u64,
    out_bam: Option<PathBuf>,
    #[serde(default = "default_true")]
    sort_out_bam: bool,
    #[serde(default = "default_samtools")]
    samtools_exec: String,
    tmp_root: Option<PathBuf>,
    bam_sort_threads: Option<NonZeroUsize>,
    bam_sort_memory_mb: Option<NonZeroUsize>,
    auto_sort_limit_mb: Option<NonZeroUsize>,
    #[serde(default = "default_threads")]
    threads: usize,
}

fn default_cov_fraction() -> f64 {
    1.0
}

fn default_read_layout() -> String {
    "PE".to_string()
}

fn default_true() -> bool {
    true
}

fn default_samtools() -> String {
    "samtools".to_string()
}

fn default_threads() -> usize {
    1
}

pub fn run(args: CountDgeArgs) -> Result<()> {
    let spec_text = fs::read_to_string(&args.spec)
        .with_context(|| format!("Failed to read count-dge spec {}", args.spec.display()))?;
    let spec: CountDgeSpec = serde_json::from_str(&spec_text)
        .with_context(|| format!("Failed to parse count-dge spec {}", args.spec.display()))?;

    if spec.inputs.is_empty() {
        bail!("count-dge requires at least one input BAM in inputs");
    }

    if spec.defer_coverage_sampling && (!spec.collect_coverage || spec.out_bam.is_none()) {
        bail!("defer_coverage_sampling requires coverage and a final BAM");
    }

    let (header, target_names) = load_star_bam_header(&spec.inputs)?;

    let threads = spec.threads.max(1);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .context("Failed to create rayon thread pool")?;

    let (gene_map, gene_models) = if spec.gene_names_in_spec && !spec.collect_coverage {
        (
            spec.genes
                .iter()
                .map(|[id, name]| (id.clone(), name.clone()))
                .collect(),
            GeneBodyModels::default(),
        )
    } else if let Some(ref gtf_path) = spec.gtf {
        load_gtf_data(gtf_path, spec.collect_coverage)?
    } else {
        (FxHashMap::default(), GeneBodyModels::default())
    };

    let tid_by_name: FxHashMap<&str, usize> = target_names
        .iter()
        .enumerate()
        .map(|(tid, name)| (name.as_str(), tid))
        .collect();

    let exon_chrom = load_saf_intervals(&spec.exon_saf, false)?;
    let exon_by_tid = build_tid_interval_table(exon_chrom, &tid_by_name, target_names.len());

    let intron_by_tid = if spec.count_introns {
        if let Some(ref intron_saf) = spec.intron_saf {
            let intron_chrom = load_saf_intervals(intron_saf, true)?;
            build_tid_interval_table(intron_chrom, &tid_by_name, target_names.len())
        } else {
            Vec::new()
        }
    } else {
        Vec::new()
    };

    let mut cov_by_tid: Vec<Option<FxHashMap<i64, Vec<usize>>>> =
        (0..target_names.len()).map(|_| None).collect();
    for ((chrom, bin_id), ids) in &gene_models.index {
        if let Some(&tid) = tid_by_name.get(chrom.as_str()) {
            let bins = cov_by_tid[tid].get_or_insert_with(FxHashMap::default);
            bins.insert(*bin_id, ids.clone());
        }
    }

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

    let io_threads_per_input = (threads / 4 / spec.inputs.len()).saturating_sub(1);
    let pass1_threads = if io_threads_per_input > 0 {
        threads - spec.inputs.len() * (io_threads_per_input + 1)
    } else {
        threads
    };
    let pass1_pool = (pass1_threads != threads)
        .then(|| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(pass1_threads)
                .build()
        })
        .transpose()?;
    let pass1_started = std::time::Instant::now();
    eprintln!(
        "count-dge pass 1: {pass1_threads} compute worker(s), {io_threads_per_input} BGZF worker(s) per input"
    );
    let pass1_states: Vec<InputPass1State> =
        pass1_pool.as_ref().unwrap_or(&pool).install(|| {
            spec.inputs
                .par_iter()
                .map(|input| {
                    run_input_pass1(
                        input,
                        &spec,
                        &exon_by_tid,
                        &intron_by_tid,
                        &cov_by_tid,
                        &gene_models,
                        &bc_to_idx,
                        &gene_to_idx,
                        io_threads_per_input,
                    )
                })
                .collect::<Result<Vec<InputPass1State>>>()
        })?;
    drop(pass1_pool);
    eprintln!(
        "count-dge pass 1 total: {:.2}s",
        pass1_started.elapsed().as_secs_f64()
    );

    let MergedCounts {
        total_read_stats,
        mut coverage,
        read_exon,
        read_intron,
        per_bc_pass1,
    } = merge_input_counts(&spec, pass1_states);

    let stats_root = spec.out_dir.join("stats");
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
        spec.ham_dist > 0 && spec.out_bam.is_some(),
    );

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

    drop((global_umi_freq, gene_umi_freq));

    let expression_root = spec.out_dir.join("expression");
    type MatrixCountTable = FxHashMap<usize, FxHashMap<usize, u64>>;
    let mut matrix_jobs: Vec<(&MatrixCountTable, Option<&MatrixCountTable>, String)> = vec![
        (&umi_exon_counts, None, format!("{}.exon.umi", spec.project)),
        (&read_exon, None, format!("{}.exon.read", spec.project)),
    ];
    if spec.count_introns {
        matrix_jobs.push((
            &umi_intron_counts,
            None,
            format!("{}.intron.umi", spec.project),
        ));
        matrix_jobs.push((&umi_inex_counts, None, format!("{}.inex.umi", spec.project)));
        matrix_jobs.push((&read_intron, None, format!("{}.intron.read", spec.project)));
        matrix_jobs.push((
            &read_exon,
            Some(&read_intron),
            format!("{}.inex.read", spec.project),
        ));
    }
    pool.install(|| {
        matrix_jobs
            .par_iter()
            .try_for_each(|(counts, additional_counts, subdir_name)| {
                write_sparse_matrix_with_additional(
                    counts,
                    *additional_counts,
                    &spec.genes,
                    &spec.barcodes,
                    &expression_root,
                    subdir_name,
                )
            })
    })?;

    let cell_stats = CellMatrixStats {
        schema_version: 1,
        read_count_unit: spec.read_count_unit.clone(),
        umi: summarize_exon_intron(&umi_exon_counts, &umi_intron_counts, &spec.barcodes),
        read: summarize_exon_intron(&read_exon, &read_intron, &spec.barcodes),
    };
    write_json_atomic(
        &stats_root.join(format!("{}.cell_matrix_stats.json", spec.project)),
        &cell_stats,
    )?;

    // The sorting process overlaps with BAM writeback. Free the matrices
    // before spawning it so only correction and annotation data remain live.
    drop((
        read_exon,
        read_intron,
        umi_exon_counts,
        umi_intron_counts,
        umi_inex_counts,
        cell_stats,
    ));

    if let Some(ref out_bam) = spec.out_bam {
        write_final_tagged_bam(
            out_bam,
            &spec,
            &header,
            &exon_by_tid,
            &intron_by_tid,
            &gene_map,
            &bc_to_idx,
            &gene_to_idx,
            &correction_map,
            threads,
            &mut coverage,
            &cov_by_tid,
            &gene_models,
        )?;
    }

    write_read_stats(&stats_root, &spec, total_read_stats, coverage)
}
