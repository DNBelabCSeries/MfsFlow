mod correct_bc;
mod count_dge;
mod dge;
mod fc_postprocess;
mod feature_counts;
mod fqfilter;

use anyhow::Result;
use clap::{Parser, Subcommand};

#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

#[derive(Parser)]
#[command(name = "mfs-accel", version, about = "MfsFlow Rust accelerator CLI")]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Post-process featureCounts BAMs (intron assignment, gene-body coverage, read stats)
    FcPostprocess(fc_postprocess::FcPostprocessArgs),
    /// Correct BC tags and split UMI/internal BAM records
    CorrectBc(correct_bc::CorrectBcArgs),
    /// Filter FASTQ pairs, collect Q30/BC stats, and emit raw tagged BAM
    Fqfilter(fqfilter::FqfilterArgs),
    /// Stream original FASTQ pairs in parallel and emit sharded raw tagged BAMs (bypasses split_fastq)
    FqfilterStream(fqfilter::FqfilterStreamArgs),
    /// Parallel DGE counting, UMI clustering, MEX matrix export, and UB BAM output
    Dge(dge::DgeArgs),
    /// Fused Counting + DGE directly from STAR BAMs with single final BAM output
    CountDge(count_dge::CountDgeArgs),
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Commands::FcPostprocess(args) => fc_postprocess::run(args),
        Commands::CorrectBc(args) => correct_bc::run(args),
        Commands::Fqfilter(args) => fqfilter::run(args),
        Commands::FqfilterStream(args) => fqfilter::run_stream(args),
        Commands::Dge(args) => dge::run(args),
        Commands::CountDge(args) => count_dge::run(args),
    }
}
