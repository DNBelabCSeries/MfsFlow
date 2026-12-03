use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;

use anyhow::{Context, Result};
use clap::Args;
use rust_htslib::bam::{CompressionLevel, Header, Read as BamRead, Reader, Writer};
use rustc_hash::FxHashMap;

mod annotation;
mod coverage;
mod introns;
mod pairing;
mod processing;
mod record;
#[cfg(test)]
mod tests;

use annotation::GeneModel;
pub(crate) use annotation::{
    load_gtf_data, merge_half_open_intervals, open_text_reader, GeneBodyModels,
};
#[cfg(test)]
use coverage::project_blocks_to_gene_body;
pub(crate) use coverage::{should_sample_for_coverage, update_coverage_from_bins};
#[cfg(test)]
use introns::best_intron_assignment;
use introns::load_saf_interval_index;
pub(crate) use introns::{
    best_intron_assignment_from_bins, effective_intron_is_reverse, strand_slot, IntronChromBins,
    IntronEntry,
};
use processing::process_records;
#[cfg(test)]
use record::aux_string;
pub(crate) use record::{aux_str, fill_alignment_blocks_0based, set_string_tag};

#[derive(Args, Debug, Clone)]
pub struct FcPostprocessArgs {
    /// Input featureCounts BAM file
    #[arg(long)]
    pub input: PathBuf,

    /// Output processed BAM file
    #[arg(long)]
    pub output: PathBuf,

    /// Output JSON path for read_stats and coverage
    #[arg(long)]
    pub stats_out: PathBuf,

    /// Source label (e.g. UMI or Internal)
    #[arg(long)]
    pub source_label: String,

    /// Strand mode (0=unstranded, 1=stranded, 2=reversely stranded)
    #[arg(long, default_value_t = 0)]
    pub strand_mode: i32,

    /// Optional intron SAF file for hybrid intron assignment
    #[arg(long)]
    pub intron_saf: Option<PathBuf>,

    /// Optional GTF file for gene_name mapping and gene-body coverage
    #[arg(long)]
    pub gtf: Option<PathBuf>,

    /// Enable gene-body coverage calculation
    #[arg(long, default_value_t = false)]
    pub collect_coverage: bool,

    /// Deterministic sampling fraction for gene-body coverage
    #[arg(long, default_value_t = 1.0)]
    pub coverage_sample_fraction: f64,

    /// Seed for deterministic gene-body coverage sampling
    #[arg(long, default_value_t = 42)]
    pub coverage_sample_seed: i64,

    /// BAM reader/writer thread count
    #[arg(long, default_value_t = 4)]
    pub threads: usize,
}

pub fn run(args: FcPostprocessArgs) -> Result<()> {
    let (gene_map, gene_models) = if let Some(ref gtf_path) = args.gtf {
        load_gtf_data(gtf_path, args.collect_coverage)?
    } else {
        (FxHashMap::default(), GeneBodyModels::default())
    };

    let intron_index = if let Some(ref saf_path) = args.intron_saf {
        load_saf_interval_index(saf_path)?
    } else {
        FxHashMap::default()
    };

    let mut reader = Reader::from_path(&args.input)
        .with_context(|| format!("Failed to open input BAM {}", args.input.display()))?;
    let extra_threads = args.threads.saturating_sub(1);
    let writer_threads = extra_threads.div_ceil(2);
    let reader_threads = extra_threads / 2;
    if reader_threads > 0 {
        let _ = reader.set_threads(reader_threads);
    }

    let header_view = reader.header().clone();
    let header = Header::from_template(&header_view);
    let target_names: Vec<String> = (0..header_view.target_count())
        .map(|tid| String::from_utf8_lossy(header_view.tid2name(tid)).into_owned())
        .collect();
    let tid_by_name: FxHashMap<&str, usize> = target_names
        .iter()
        .enumerate()
        .map(|(tid, name)| (name.as_str(), tid))
        .collect();

    let mut intron_by_tid: Vec<Option<IntronChromBins>> =
        (0..target_names.len()).map(|_| None).collect();
    for ((chrom, strand, bin_id), entries) in intron_index {
        if let Some(&tid) = tid_by_name.get(chrom.as_str()) {
            let slot = strand_slot(&strand);
            let bins = intron_by_tid[tid].get_or_insert_with(Default::default);
            bins[slot].insert(bin_id, entries);
        }
    }

    let mut cov_by_tid: Vec<Option<FxHashMap<i64, Vec<usize>>>> =
        (0..target_names.len()).map(|_| None).collect();
    for ((chrom, bin_id), ids) in gene_models.index {
        if let Some(&tid) = tid_by_name.get(chrom.as_str()) {
            let bins = cov_by_tid[tid].get_or_insert_with(FxHashMap::default);
            bins.insert(bin_id, ids);
        }
    }

    let mut writer = Writer::from_path(&args.output, &header, rust_htslib::bam::Format::Bam)
        .with_context(|| format!("Failed to open output BAM {}", args.output.display()))?;
    if writer_threads > 0 {
        let _ = writer.set_threads(writer_threads);
    }
    let _ = writer.set_compression_level(CompressionLevel::Level(1));

    let payload = process_records(
        &args,
        &mut reader,
        writer,
        &intron_by_tid,
        &cov_by_tid,
        &gene_map,
        &gene_models.models,
    )?;

    if let Some(parent) = args.stats_out.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    let tmp_stats = args
        .stats_out
        .with_extension(format!("{}.tmp.json", std::process::id()));
    {
        let file = File::create(&tmp_stats)?;
        let mut bw = BufWriter::new(file);
        serde_json::to_writer(&mut bw, &payload)?;
        bw.flush()?;
    }
    fs::rename(&tmp_stats, &args.stats_out)?;

    Ok(())
}
