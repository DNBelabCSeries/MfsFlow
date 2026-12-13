use std::fs::File;
use std::io::{BufWriter, Write};
use std::sync::{mpsc, Arc};

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::Header;
use rustc_hash::FxHashMap;

use super::bam_output::bgzf_workers_per_file;
use super::{
    fixed_barcode_corrector, new_fastq_chunk_pool, process_mate_chunk_slice, recycle_mate_group,
    stream_group_chunks, write_flat_batch, BamOutput, BamWriteScratch, FastqChunkPool,
    FlatBamBatch, FqfilterStreamArgs, FqfilterStreamSpec, MateGroupChunk, Q30Counters,
    DEFAULT_CHUNK_RECORDS,
};

const STREAM_SUB_SLICE_SIZE: usize = 2048;

fn read_all_groups(
    spec: &FqfilterStreamSpec,
    parallel_mates: bool,
    recycle_pool: &FastqChunkPool,
    mut on_chunk: impl FnMut(MateGroupChunk) -> Result<bool>,
) -> Result<()> {
    let mut total = 0usize;
    // Only the active lane needs reader threads. Its mates can decode in
    // parallel without changing which batches reach the BAM shards first.
    for group in &spec.groups {
        if spec.read_limit > 0 && total >= spec.read_limit {
            break;
        }
        let remaining = (spec.read_limit > 0).then(|| spec.read_limit - total);
        let mut keep_reading = true;
        total += stream_group_chunks(
            &group.files,
            group.fixed_bc.as_deref(),
            DEFAULT_CHUNK_RECORDS,
            parallel_mates,
            remaining,
            recycle_pool,
            |chunk| {
                keep_reading = on_chunk(chunk)?;
                Ok(keep_reading)
            },
        )?;
        if !keep_reading {
            break;
        }
    }
    Ok(())
}

pub fn run_stream(args: FqfilterStreamArgs) -> Result<()> {
    let spec_text = std::fs::read_to_string(&args.spec).with_context(|| {
        format!(
            "Failed to read fqfilter-stream spec {}",
            args.spec.display()
        )
    })?;
    let spec: FqfilterStreamSpec = serde_json::from_str(&spec_text).with_context(|| {
        format!(
            "Failed to parse fqfilter-stream spec {}",
            args.spec.display()
        )
    })?;

    if spec.stats_only && (args.split_fixed_barcodes || spec.fixed_barcode_split.is_some()) {
        bail!("fqfilter-stream stats_only cannot write corrected BAMs");
    }
    if !spec.stats_only && spec.out_bams.is_empty() {
        bail!("fqfilter-stream requires at least one output BAM in out_bams");
    }

    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"HD")
            .push_tag(b"VN", "1.6")
            .push_tag(b"SO", "unsorted"),
    );
    let cl = if spec.command_line.is_empty() {
        "mfs-accel fqfilter-stream"
    } else {
        spec.command_line.as_str()
    };
    header.push_record(
        HeaderRecord::new(b"PG")
            .push_tag(b"ID", "MfsFlow-fqfilter")
            .push_tag(b"PN", "MfsFlow-fqfilter")
            .push_tag(b"VN", "3.0")
            .push_tag(b"CL", cl),
    );

    let threads = spec.threads.max(1);
    let max_mates = spec
        .groups
        .iter()
        .map(|g| g.files.len())
        .max()
        .unwrap_or(1)
        .max(1);
    let parallel_mates = max_mates > 1 && threads.saturating_sub(2) >= max_mates;
    let mate_workers = if parallel_mates { max_mates } else { 0 };
    let reader_threads = usize::from(threads > 1) + mate_workers;
    let rem = threads - reader_threads - 1;
    let compute_workers = if spec.stats_only {
        rem.min(DEFAULT_CHUNK_RECORDS.div_ceil(STREAM_SUB_SLICE_SIZE))
    } else if rem >= 2 {
        (rem / 4).clamp(1, DEFAULT_CHUNK_RECORDS.div_ceil(STREAM_SUB_SLICE_SIZE))
    } else {
        0
    };
    let writer_budget = if spec.stats_only {
        0
    } else {
        rem - compute_workers
    };
    let writer_workers = writer_budget.min(spec.out_bams.len());
    let split = spec.fixed_barcode_split.as_ref();
    let bam_file_count = spec.out_bams.len() * (1 + usize::from(split.is_some()));
    let extra_bgzf_threads = if spec.stats_only {
        0
    } else {
        bgzf_workers_per_file(writer_budget - writer_workers, bam_file_count)
    };
    eprintln!(
        "fqfilter-stream: {threads} thread budget, {reader_threads} reader(s) \
         (groups=1, parallel_mates={parallel_mates}), \
         {compute_workers} compute worker(s), {writer_workers} writer(s) \
         ({extra_bgzf_threads} BGZF compression worker(s) per BAM), {} BAM shard(s)",
        spec.out_bams.len()
    );

    let corrector = fixed_barcode_corrector(
        args.split_fixed_barcodes,
        split,
        &spec.groups,
        spec.out_bams.len(),
    )?;
    let mut writers = spec
        .out_bams
        .iter()
        .filter(|_| !spec.stats_only)
        .enumerate()
        .map(|(index, path)| {
            BamOutput::open(
                path,
                split.map(|split| split.out_internal_bams[index].as_path()),
                &header,
                corrector.as_ref(),
                extra_bgzf_threads,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    let pool = (compute_workers > 0)
        .then(|| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(compute_workers)
                .build()
                .context("Failed to create rayon thread pool")
        })
        .transpose()?;

    let mut bc_stats: FxHashMap<Vec<u8>, u64> = FxHashMap::default();
    let mut q30_counters = Q30Counters::default();
    let fastq_chunk_pool = new_fastq_chunk_pool();
    let mut shard_idx = 0usize;
    let shard_count = writers.len();
    let mut consume_chunk = |chunk: &MateGroupChunk,
                             write: &mut dyn FnMut(usize, FlatBamBatch) -> Result<()>|
     -> Result<()> {
        let len = chunk.len();
        if len == 0 {
            return Ok(());
        }
        let process_slice = |start: usize| {
            let end = (start + STREAM_SUB_SLICE_SIZE).min(len);
            process_mate_chunk_slice(
                chunk,
                start..end,
                &spec.base_definitions,
                &spec.patterns,
                spec.bc_filter,
                spec.umi_filter,
                !spec.stats_only,
            )
        };
        let outputs = if let Some(pool) = &pool {
            let starts: Vec<usize> = (0..len).step_by(STREAM_SUB_SLICE_SIZE).collect();
            pool.install(|| {
                starts
                    .into_par_iter()
                    .map(process_slice)
                    .collect::<Result<Vec<_>>>()
            })?
        } else {
            (0..len)
                .step_by(STREAM_SUB_SLICE_SIZE)
                .map(process_slice)
                .collect::<Result<Vec<_>>>()?
        };
        for out in outputs {
            for (bc, cnt) in out.bc_stats {
                *bc_stats.entry(bc).or_insert(0) += cnt;
            }
            q30_counters.merge(&out.q30_counters);
            if !out.batch.is_empty() {
                write(shard_idx % shard_count, out.batch)?;
                shard_idx += 1;
            }
        }
        Ok(())
    };

    if writer_workers == 0 {
        let mut scratch = BamWriteScratch::default();
        if reader_threads == 0 {
            read_all_groups(&spec, false, &fastq_chunk_pool, |chunk| {
                consume_chunk(&chunk, &mut |shard, batch| {
                    write_flat_batch(&mut writers[shard], &mut scratch, &batch)
                })?;
                recycle_mate_group(&fastq_chunk_pool, chunk);
                Ok(true)
            })?;
        } else {
            std::thread::scope(|scope| -> Result<()> {
                let (reader_tx, reader_rx) = mpsc::sync_channel::<Result<MateGroupChunk>>(4);
                let spec_ref = &spec;
                let reader_pool = Arc::clone(&fastq_chunk_pool);
                let reader = scope.spawn(move || {
                    if let Err(err) =
                        read_all_groups(spec_ref, parallel_mates, &reader_pool, |chunk| {
                            Ok(reader_tx.send(Ok(chunk)).is_ok())
                        })
                    {
                        let _ = reader_tx.send(Err(err));
                    }
                });
                let mut process_res = Ok(());
                for item in reader_rx {
                    match item {
                        Ok(chunk) => {
                            if let Err(err) = consume_chunk(&chunk, &mut |shard, batch| {
                                write_flat_batch(&mut writers[shard], &mut scratch, &batch)
                            }) {
                                process_res = Err(err);
                                break;
                            }
                            recycle_mate_group(&fastq_chunk_pool, chunk);
                        }
                        Err(err) => {
                            process_res = Err(err);
                            break;
                        }
                    }
                }
                let read_res = reader
                    .join()
                    .map_err(|_| anyhow::anyhow!("fqfilter-stream reader panicked"));
                process_res.and(read_res)
            })?;
        }
        drop(writers);
    } else {
        std::thread::scope(|scope| -> Result<()> {
            let mut writer_groups: Vec<Vec<BamOutput<'_>>> =
                (0..writer_workers).map(|_| Vec::new()).collect();
            for (shard, writer) in writers.into_iter().enumerate() {
                writer_groups[shard % writer_workers].push(writer);
            }
            let mut shard_txs = Vec::with_capacity(writer_workers);
            let mut writer_handles = Vec::with_capacity(writer_workers);
            for mut group in writer_groups {
                let (tx, rx) = mpsc::sync_channel::<(usize, FlatBamBatch)>(4);
                shard_txs.push(tx);
                writer_handles.push(scope.spawn(move || -> Result<()> {
                    let mut scratch = BamWriteScratch::default();
                    for (local_shard, batch) in rx {
                        write_flat_batch(&mut group[local_shard], &mut scratch, &batch)?;
                    }
                    Ok(())
                }));
            }

            let (reader_tx, reader_rx) = mpsc::sync_channel::<Result<MateGroupChunk>>(4);
            let spec_ref = &spec;
            let reader_pool = Arc::clone(&fastq_chunk_pool);
            let reader = scope.spawn(move || {
                if let Err(err) = read_all_groups(spec_ref, parallel_mates, &reader_pool, |chunk| {
                    Ok(reader_tx.send(Ok(chunk)).is_ok())
                }) {
                    let _ = reader_tx.send(Err(err));
                }
            });

            let mut processing = Ok(());
            for item in reader_rx {
                match item {
                    Ok(chunk) => {
                        if let Err(err) = consume_chunk(&chunk, &mut |shard, batch| {
                            shard_txs[shard % writer_workers]
                                .send((shard / writer_workers, batch))
                                .map_err(|_| anyhow::anyhow!("fqfilter-stream writer stopped"))
                        }) {
                            processing = Err(err);
                            break;
                        }
                        recycle_mate_group(&fastq_chunk_pool, chunk);
                    }
                    Err(err) => {
                        processing = Err(err);
                        break;
                    }
                }
            }
            drop(shard_txs);

            let read_result = reader
                .join()
                .map_err(|_| anyhow::anyhow!("fqfilter-stream reader panicked"));
            let mut write_result = Ok(());
            for handle in writer_handles {
                let result = handle
                    .join()
                    .map_err(|_| anyhow::anyhow!("fqfilter-stream writer panicked"))
                    .and_then(|result| result);
                write_result = write_result.and(result);
            }
            processing.and(write_result).and(read_result)
        })?;
    }

    {
        let mut f = BufWriter::new(File::create(&spec.out_bc_stats)?);
        for (bc, count) in &bc_stats {
            writeln!(f, "{}\t{}", String::from_utf8_lossy(bc), count)?;
        }
        f.flush()?;
    }

    let q30_stats = q30_counters.to_btree_map();
    {
        let mut f = BufWriter::new(File::create(&spec.out_q30_stats)?);
        writeln!(f, "metric\ttotal_bases\tq30_bases")?;
        for (metric, (total_bases, q30_bases)) in &q30_stats {
            writeln!(f, "{metric}\t{total_bases}\t{q30_bases}")?;
        }
        f.flush()?;
    }

    Ok(())
}
