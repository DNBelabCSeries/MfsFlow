use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;

use anyhow::{Context, Result};
use clap::Args;
use rust_htslib::bam::{CompressionLevel, Header, Read as BamRead, Reader, Record, Writer};
use rust_htslib::tpool::ThreadPool;
use serde::Serialize;

mod barcode;
mod sequence;
#[cfg(test)]
mod tests;

#[cfg(test)]
use barcode::aux_string;
pub(crate) use barcode::{BarcodeCorrector, BarcodeRoute, CorrectionScratch};

#[derive(Args, Debug, Clone)]
pub struct CorrectBcArgs {
    /// Input raw tagged BAM file
    #[arg(long)]
    pub input: PathBuf,

    /// Output UMI BAM file
    #[arg(long)]
    pub out_umi: PathBuf,

    /// Output internal BAM file
    #[arg(long)]
    pub out_internal: PathBuf,

    /// Barcode binning map file (or /dev/null)
    #[arg(long)]
    pub binmap: PathBuf,

    /// Expected ID barcode map TSV
    #[arg(long)]
    pub idmap: Option<PathBuf>,

    /// Drop reads without a matched well_id instead of writing them to UMI BAM
    #[arg(long, default_value_t = false)]
    pub drop_unassigned: bool,

    /// Optional JSON path to record dropped Unused BC pair counts
    #[arg(long)]
    pub unused_stats_out: Option<PathBuf>,

    /// BAM reader/writer thread count
    #[arg(long, default_value_t = 1)]
    pub threads: usize,
}

#[derive(Debug, Serialize)]
struct UnusedStats {
    unused_bc_reads: u64,
}

fn is_pair_representative(record: &Record) -> bool {
    if record.is_secondary() || record.is_supplementary() {
        return false;
    }
    if !record.is_paired() {
        return true;
    }
    record.is_first_in_template()
}

pub fn run(args: CorrectBcArgs) -> Result<()> {
    let corrector = BarcodeCorrector::new(Some(&args.binmap), args.idmap.as_deref())?;

    let mut reader = Reader::from_path(&args.input)
        .with_context(|| format!("Failed to open input BAM {}", args.input.display()))?;

    let header = Header::from_template(reader.header());
    let mut out_umi = Writer::from_path(&args.out_umi, &header, rust_htslib::bam::Format::Bam)
        .with_context(|| format!("Failed to open UMI BAM {}", args.out_umi.display()))?;
    let mut out_int = Writer::from_path(&args.out_internal, &header, rust_htslib::bam::Format::Bam)
        .with_context(|| {
            format!(
                "Failed to open internal BAM {}",
                args.out_internal.display()
            )
        })?;
    // Filtering already parallelizes across files. Standalone calls with
    // a larger budget share BGZF workers between the reader and both writers.
    if args.threads > 1 {
        let workers = u32::try_from(args.threads - 1).context("Invalid thread budget")?;
        let pool = ThreadPool::new(workers)?;
        reader.set_thread_pool(&pool)?;
        out_umi.set_thread_pool(&pool)?;
        out_int.set_thread_pool(&pool)?;
    }
    let _ = out_umi.set_compression_level(CompressionLevel::Level(1));
    let _ = out_int.set_compression_level(CompressionLevel::Level(1));

    let mut unused_bc_reads: u64 = 0;
    let mut record = Record::new();
    let mut scratch = CorrectionScratch::default();

    while let Some(res) = reader.read(&mut record) {
        res.context("Error reading BAM record")?;
        match corrector.correct(&mut record, &mut scratch, args.drop_unassigned)? {
            BarcodeRoute::Umi => out_umi.write(&record)?,
            BarcodeRoute::Internal => out_int.write(&record)?,
            BarcodeRoute::Drop if is_pair_representative(&record) => unused_bc_reads += 1,
            BarcodeRoute::Drop => {}
        }
    }

    drop(out_umi);
    drop(out_int);

    if let Some(ref stats_path) = args.unused_stats_out {
        if let Some(parent) = stats_path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)?;
            }
        }
        let tmp_path = stats_path.with_extension(format!("{}.tmp.json", std::process::id()));
        {
            let file = File::create(&tmp_path)?;
            let mut bw = BufWriter::new(file);
            serde_json::to_writer(&mut bw, &UnusedStats { unused_bc_reads })?;
            bw.flush()?;
        }
        fs::rename(&tmp_path, stats_path)?;
    }

    Ok(())
}
