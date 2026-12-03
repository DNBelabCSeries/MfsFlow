//! High-performance parallel pipeline for BAM processing.

use std::collections::{HashMap, HashSet};
use std::path::PathBuf;
use std::time::Instant;

use anyhow::{bail, Context, Result};
use rust_htslib::bam::{self, Read};

use crate::consensus::ConsensusTables;
use crate::isoform::GeneIsoformMap;
use crate::matrix::MoleculeSummary;

mod alignment;
mod annotation;
mod files;
mod molecule;
mod regions;
mod scheduling;
#[cfg(test)]
mod tests;
mod writer;

pub use annotation::load_genes_from_gtf;
use annotation::{load_cell_set, load_gene_set, load_isoform_indices};
use files::{prepare_bam_output, publish_bam, remove_path_if_present, temporary_sibling};
use scheduling::process_contigs;
use writer::start_bam_writer;

#[derive(Debug, Clone)]
pub struct GeneInfo {
    pub gene_id: String,
    pub seqid: String,
    pub start: i64,
    pub end: i64,
    pub tid: u32,
}

#[derive(Debug, Clone)]
pub struct PipelineConfig {
    pub input_bam: PathBuf,
    pub output_bam: PathBuf,
    pub gtf_file: PathBuf,
    pub isoform_file: Option<PathBuf>,
    pub junction_file: Option<PathBuf>,
    pub dump_index: Option<PathBuf>,
    pub matrix_out: Option<PathBuf>,
    pub counts_tsv: Option<PathBuf>,
    pub molecules_tsv: Option<PathBuf>,
    pub threads: usize,
    pub single_end: bool,
    pub skip_iso: bool,
    pub umi_tag: String,
    pub cell_tag: String,
    pub cells_file: Option<PathBuf>,
    pub genes_file: Option<PathBuf>,
    pub contig: Option<String>,
    pub gene_identifier: String,
}

type GeneBatch = (Vec<bam::Record>, Vec<MoleculeSummary>);

struct GeneProcessingContext<'a> {
    config: &'a PipelineConfig,
    cell_set: Option<&'a HashSet<String>>,
    tables: &'a ConsensusTables,
    isoform_map: Option<&'a GeneIsoformMap>,
    refskip_map: Option<&'a GeneIsoformMap>,
    collect_quantification: bool,
}

/// Run the full pipeline
pub fn run_pipeline(config: PipelineConfig) -> Result<()> {
    let start_time = Instant::now();

    prepare_bam_output(&config.input_bam, &config.output_bam)?;

    if config.matrix_out.is_some() && config.skip_iso {
        bail!("--matrix-out requires isoform calling; remove --skip-iso");
    }

    if !config.skip_iso {
        match (&config.isoform_file, &config.junction_file) {
            (Some(_), None) | (None, Some(_)) => {
                bail!("--isoform and --junction must be provided together");
            }
            _ => {}
        }
    }

    let cell_set = if let Some(ref path) = config.cells_file {
        println!("Loading cell barcodes from {:?}", path);
        Some(load_cell_set(path)?)
    } else {
        None
    };

    let gene_set = if let Some(ref path) = config.genes_file {
        println!("Loading gene filter list from {:?}", path);
        Some(load_gene_set(path)?)
    } else {
        None
    };

    let header = {
        let bam = bam::Reader::from_path(&config.input_bam)
            .with_context(|| format!("Opening input BAM: {:?}", config.input_bam))?;
        bam::Header::from_template(bam.header())
    };

    // Fail before creating any output when the required BAM index is missing
    // or unreadable. Each worker relies on IndexedReader::fetch below.
    bam::IndexedReader::from_path(&config.input_bam)
        .with_context(|| format!("Opening BAM index for input: {:?}", config.input_bam))?;

    println!("Reading gene coordinates from {:?}", config.gtf_file);
    let genes = {
        let header_view = bam::HeaderView::from_header(&header);
        load_genes_from_gtf(
            &config.gtf_file,
            &header_view,
            config.contig.as_deref(),
            gene_set.as_ref(),
            &config.gene_identifier,
        )?
    };

    if genes.is_empty() {
        bail!("No matching genes found from GTF and BAM contigs.");
    }
    println!("Total genes scheduled for stitching: {}", genes.len());

    let (isoform_map, refskip_map) = load_isoform_indices(&config, gene_set.as_ref())?;

    // Group genes by chromosome tid to guarantee coordinate-sorted output
    let mut genes_by_tid: HashMap<u32, Vec<GeneInfo>> = HashMap::new();
    for gene in genes {
        genes_by_tid.entry(gene.tid).or_default().push(gene);
    }
    for genes_of_chr in genes_by_tid.values_mut() {
        genes_of_chr.sort_unstable_by(|a, b| {
            (a.start, a.end, a.gene_id.as_str()).cmp(&(b.start, b.end, b.gene_id.as_str()))
        });
    }

    let mut tids: Vec<u32> = genes_by_tid.keys().copied().collect();
    tids.sort_unstable();

    let num_threads = config.threads.max(1);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(num_threads)
        .build()
        .context("Failed to build Rayon thread pool")?;

    // Write to a sibling temporary BAM. The final BAM is published only after
    // all workers finish and the index has been built successfully.
    let staging_bam = temporary_sibling(&config.output_bam, "bam");
    let staging_bai = PathBuf::from(format!("{}.bai", staging_bam.display()));
    let (tx, writer_thread) = start_bam_writer(&config, &staging_bam, &header, num_threads);
    let collect_quantification = config.matrix_out.is_some()
        || config.counts_tsv.is_some()
        || config.molecules_tsv.is_some();

    let tables = ConsensusTables::new();
    let config_ref = &config;
    let cell_set_ref = cell_set.as_ref();
    let iso_ref = isoform_map.as_ref();
    let jun_ref = refskip_map.as_ref();
    let header_view = bam::HeaderView::from_header(&header);
    let gene_context = GeneProcessingContext {
        config: config_ref,
        cell_set: cell_set_ref,
        tables: &tables,
        isoform_map: iso_ref,
        refskip_map: jun_ref,
        collect_quantification,
    };

    println!(
        "Stitching reads across {} contig(s) using {} thread(s)...",
        tids.len(),
        num_threads
    );

    let processing_result = process_contigs(
        tids,
        &genes_by_tid,
        &header_view,
        &gene_context,
        &pool,
        num_threads,
        &tx,
    );

    // Drop sender to signal writer thread to finish
    drop(tx);

    let writer_result = writer_thread
        .join()
        .map_err(|_| anyhow::anyhow!("Writer thread panicked"))?;

    let (written, quantifier) = match (processing_result, writer_result) {
        (Ok(()), Ok((written, _, quantifier))) => (written, quantifier),
        (Err(process_error), Ok(_)) => {
            remove_path_if_present(&staging_bam);
            remove_path_if_present(&staging_bai);
            return Err(process_error);
        }
        (Ok(()), Err(writer_error)) => {
            remove_path_if_present(&staging_bam);
            remove_path_if_present(&staging_bai);
            return Err(writer_error);
        }
        (Err(process_error), Err(_writer_error)) => {
            remove_path_if_present(&staging_bam);
            remove_path_if_present(&staging_bai);
            return Err(process_error);
        }
    };

    publish_bam(
        &staging_bam,
        &staging_bai,
        &config.output_bam,
        written,
        num_threads,
    )?;

    // Export quantification matrices if requested
    if let Some(ref mex_dir) = config.matrix_out {
        quantifier.export_mex(mex_dir)?;
    }
    if let Some(ref counts_path) = config.counts_tsv {
        quantifier.export_counts_tsv(counts_path)?;
    }
    if let Some(ref mol_path) = config.molecules_tsv {
        quantifier.export_molecules_tsv(mol_path)?;
    }

    let elapsed = start_time.elapsed();
    println!(
        "Finished writing {} stitched molecules to {:?}, took {:.2}s.",
        written,
        config.output_bam,
        elapsed.as_secs_f64()
    );

    Ok(())
}
