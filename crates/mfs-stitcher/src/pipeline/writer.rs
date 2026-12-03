use std::path::Path;
use std::sync::mpsc::{sync_channel, SyncSender};
use std::thread::{self, JoinHandle};

use anyhow::{Context, Result};
use rust_htslib::bam;

use crate::matrix::IsoformQuantifier;

use super::{GeneBatch, PipelineConfig};

type WriterResult = Result<(usize, usize, IsoformQuantifier)>;

pub(super) fn start_bam_writer(
    config: &PipelineConfig,
    staging_bam: &Path,
    header: &bam::Header,
    num_threads: usize,
) -> (SyncSender<GeneBatch>, JoinHandle<WriterResult>) {
    // Keep only a small number of completed clusters in flight.  A single
    // high-depth cluster can be large, so a fixed queue of 64 items could
    // otherwise turn writer backpressure into a large memory spike.
    let channel_capacity = num_threads.saturating_mul(2).clamp(2, 16);
    let (tx, rx) = sync_channel::<GeneBatch>(channel_capacity);

    let staging_bam_for_writer = staging_bam.to_path_buf();
    let header_clone = header.clone();
    let collect_matrix = config.matrix_out.is_some();
    let collect_counts = config.counts_tsv.is_some();
    let record_molecules_detail = config.molecules_tsv.is_some();

    let writer_thread = thread::spawn(move || -> Result<(usize, usize, IsoformQuantifier)> {
        let mut writer =
            bam::Writer::from_path(&staging_bam_for_writer, &header_clone, bam::Format::Bam)
                .with_context(|| {
                    format!(
                        "Creating temporary output BAM: {:?}",
                        staging_bam_for_writer
                    )
                })?;
        if num_threads > 1 {
            writer
                .set_threads(num_threads.min(4))
                .context("Enabling multi-threaded BAM output compression")?;
        }

        let mut written = 0;
        let mut batches = 0;
        let mut quantifier = IsoformQuantifier::with_options(
            collect_matrix,
            collect_counts,
            record_molecules_detail,
        );

        while let Ok((records, summaries)) = rx.recv() {
            for rec in records {
                writer.write(&rec)?;
                written += 1;
            }
            for sum in summaries {
                quantifier.add_molecule(sum, record_molecules_detail);
            }
            batches += 1;
        }

        Ok((written, batches, quantifier))
    });

    (tx, writer_thread)
}
