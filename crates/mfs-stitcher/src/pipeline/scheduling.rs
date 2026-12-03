use std::collections::HashMap;
use std::sync::mpsc::SyncSender;

use anyhow::{Context, Result};
use rayon::{prelude::*, ThreadPool};
use rust_htslib::bam;

use super::molecule::process_single_gene;
use super::regions::gene_cluster_ranges;
use super::{GeneBatch, GeneInfo, GeneProcessingContext};
use crate::matrix::MoleculeSummary;

type ClusterResult = (usize, Vec<bam::Record>, Vec<MoleculeSummary>);

pub(super) fn process_contigs(
    tids: Vec<u32>,
    genes_by_tid: &HashMap<u32, Vec<GeneInfo>>,
    header_view: &bam::HeaderView,
    gene_context: &GeneProcessingContext<'_>,
    pool: &ThreadPool,
    num_threads: usize,
    tx: &SyncSender<GeneBatch>,
) -> Result<()> {
    for tid in tids {
        let genes_of_chr = &genes_by_tid[&tid];
        let chr_name = String::from_utf8_lossy(header_view.tid2name(tid)).to_string();
        // A stitched molecule can start before the GTF interval used to
        // fetch its gene (for example, when an alignment spans a long
        // intron).  Therefore, sorting inside a gene cluster is not
        // sufficient to guarantee coordinate order.  Retain one contig
        // at a time, sort all emitted molecules by BAM position, and then
        // hand the contig to the writer.  This bounds the extra memory by
        // the largest contig rather than the whole BAM.
        let mut contig_records = Vec::new();
        let mut contig_summaries = Vec::new();

        let cluster_ranges = gene_cluster_ranges(genes_of_chr);
        // Most genes form singleton clusters.  Processing a bounded batch
        // of clusters in parallel exposes useful parallelism.  Results
        // are accumulated and sorted per contig below.
        let cluster_batch_size = num_threads.saturating_mul(2).clamp(1, 8);
        for batch_start in (0..cluster_ranges.len()).step_by(cluster_batch_size) {
            let batch_end = std::cmp::min(batch_start + cluster_batch_size, cluster_ranges.len());
            // Collect the Result wrapper inside Vec rather than collecting
            // Result<Vec<_>>.  Rayon may use an unordered `while_some`
            // path for the latter, which would allow clusters to reach
            // the writer out of genomic order.
            let gene_results: Vec<Result<ClusterResult>> = pool.install(|| {
                cluster_ranges[batch_start..batch_end]
                    .par_iter()
                    .enumerate()
                    .map(|(batch_offset, &(cluster_start, cluster_end))| {
                        let cluster_index = batch_start + batch_offset;
                        let gene_cluster = &genes_of_chr[cluster_start..cluster_end];
                        let batches: Result<Vec<GeneBatch>> = gene_cluster
                            .par_iter()
                            .map_init(
                                || bam::IndexedReader::from_path(&gene_context.config.input_bam),
                                |reader_res, gene| {
                                    let reader = reader_res.as_mut().map_err(|e| {
                                        anyhow::anyhow!(
                                            "Failed to open BAM in worker thread: {}",
                                            e
                                        )
                                    })?;
                                    process_single_gene(reader, gene, gene_context)
                                },
                            )
                            .collect();
                        let batches = batches.with_context(|| {
                            format!(
                                "Error processing contig {} gene cluster {}",
                                chr_name, cluster_index
                            )
                        })?;

                        let mut cluster_records = Vec::new();
                        let mut cluster_summaries = Vec::new();
                        for (recs, sums) in batches {
                            cluster_records.extend(recs);
                            cluster_summaries.extend(sums);
                        }

                        Ok((cluster_index, cluster_records, cluster_summaries))
                    })
                    .collect()
            });

            for result in gene_results {
                let (_cluster_index, cluster_records, cluster_summaries) =
                    result.with_context(|| {
                        format!(
                            "Error processing contig {} cluster batch starting at {}",
                            chr_name, batch_start
                        )
                    })?;
                contig_records.extend(cluster_records);
                contig_summaries.extend(cluster_summaries);
            }
        }

        contig_records
            .sort_unstable_by(|a, b| a.pos().cmp(&b.pos()).then_with(|| a.qname().cmp(b.qname())));
        if !contig_records.is_empty() {
            tx.send((contig_records, contig_summaries))
                .map_err(|_| anyhow::anyhow!("Writer thread disconnected"))?;
        }
    }
    Ok(())
}
