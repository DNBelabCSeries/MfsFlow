use std::path::PathBuf;

use clap::Args;
use serde::Deserialize;

mod bam_output;
mod filter;
mod input;
mod serial;
mod stats;
mod streaming;
#[cfg(test)]
mod tests;

use bam_output::{fixed_barcode_corrector, write_flat_batch, BamOutput, BamWriteScratch};
use filter::{process_mate_chunk_slice, FlatBamBatch};
use input::{
    new_fastq_chunk_pool, recycle_mate_group, stream_group_chunks, FastqChunkPool, MateGroupChunk,
    DEFAULT_CHUNK_RECORDS,
};
pub use serial::run;
use stats::{add_q30_slot, bc_stats_inc, Q30Counters};
pub use streaming::run_stream;

#[derive(Args, Debug, Clone)]
pub struct FqfilterArgs {
    /// JSON spec describing input FASTQ groups, definitions, cutoffs, and output paths
    #[arg(long)]
    pub spec: PathBuf,
    /// Write corrected UMI and Internal BAMs directly using a fixed barcode table
    #[arg(long)]
    pub split_fixed_barcodes: bool,
}

#[derive(Args, Debug, Clone)]
pub struct FqfilterStreamArgs {
    /// JSON spec for sharded BAM output, stats_only, and barcode binmap correction
    #[arg(long)]
    pub spec: PathBuf,
    /// Write corrected UMI and Internal BAMs directly using a fixed barcode table
    #[arg(long)]
    pub split_fixed_barcodes: bool,
}

#[derive(Debug, Deserialize)]
struct FqfilterStreamSpec {
    groups: Vec<ReadGroupSpec>,
    base_definitions: Vec<BaseDefinitionSpec>,
    patterns: Vec<Option<PatternSpec>>,
    bc_filter: [usize; 2],
    umi_filter: [usize; 2],
    out_bams: Vec<PathBuf>,
    out_bc_stats: PathBuf,
    out_q30_stats: PathBuf,
    #[serde(default)]
    stats_only: bool,
    #[serde(default)]
    fixed_barcode_split: Option<FixedBarcodeSplit>,
    #[serde(default)]
    read_limit: usize,
    #[serde(default = "default_threads")]
    threads: usize,
    #[serde(default)]
    command_line: String,
}

#[derive(Debug, Deserialize)]
struct FqfilterSpec {
    groups: Vec<ReadGroupSpec>,
    base_definitions: Vec<BaseDefinitionSpec>,
    patterns: Vec<Option<PatternSpec>>,
    bc_filter: [usize; 2],
    umi_filter: [usize; 2],
    out_bam: PathBuf,
    out_bc_stats: PathBuf,
    out_q30_stats: PathBuf,
    #[serde(default)]
    fixed_barcode_split: Option<FixedBarcodeSplit>,
    #[serde(default)]
    read_limit: usize,
    #[serde(default = "default_threads")]
    threads: usize,
    #[serde(default)]
    command_line: String,
}

#[derive(Debug, Deserialize)]
struct FixedBarcodeSplit {
    idmap: PathBuf,
    #[serde(default)]
    binmap: Option<PathBuf>,
    out_internal_bams: Vec<PathBuf>,
}

fn default_threads() -> usize {
    1
}

#[derive(Debug, Deserialize)]
struct ReadGroupSpec {
    files: Vec<PathBuf>,
    fixed_bc: Option<String>,
}

#[derive(Debug, Deserialize, Default)]
struct BaseDefinitionSpec {
    #[serde(rename = "BC", default)]
    bc: Vec<[usize; 2]>,
    #[serde(rename = "UMI", default)]
    umi: Vec<[usize; 2]>,
    #[serde(rename = "cDNA", default)]
    cdna: Vec<[usize; 2]>,
}

#[derive(Debug, Deserialize)]
struct PatternSpec {
    seq: String,
    max_mm: usize,
}
