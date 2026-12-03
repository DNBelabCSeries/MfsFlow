use std::fs::File;
use std::io::{BufWriter, Write};
use std::sync::mpsc;

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::Header;
use rustc_hash::FxHashMap;

use super::{
    fixed_barcode_corrector, open_fastq_reader, process_batch, read_mate_group_records,
    write_prepared_batch, BamOutput, BamWriteScratch, FastqRecord, FqfilterStreamArgs,
    FqfilterStreamSpec, PreparedBamPair, Q30Counters,
};

const STREAM_SUB_BATCH_SIZE: usize = 4096;
type StreamBatch = Vec<(Vec<FastqRecord>, Option<String>)>;

fn read_stream_batches(
    spec: &FqfilterStreamSpec,
    batch_cap: usize,
    mut send: impl FnMut(StreamBatch) -> Result<bool>,
) -> Result<()> {
    let mut total = 0;
    let mut plus_buf = Vec::with_capacity(256);
    let mut batch = Vec::with_capacity(batch_cap);

    'groups: for group in &spec.groups {
        if spec.read_limit > 0 && total >= spec.read_limit {
            break;
        }
        if group.files.is_empty() {
            continue;
        }
        let mut readers = group
            .files
            .iter()
            .map(|path| open_fastq_reader(path))
            .collect::<Result<Vec<_>>>()?;
        let labels: Vec<_> = group
            .files
            .iter()
            .map(|path| path.display().to_string())
            .collect();
        let mut record_number = 0;
        loop {
            if spec.read_limit > 0 && total >= spec.read_limit {
                break 'groups;
            }
            record_number += 1;
            let Some(records) =
                read_mate_group_records(&mut readers, &labels, record_number, &mut plus_buf)?
            else {
                break;
            };
            total += 1;
            batch.push((records, group.fixed_bc.clone()));
            if batch.len() == batch_cap {
                let full = std::mem::replace(&mut batch, Vec::with_capacity(batch_cap));
                if !send(full)? {
                    return Ok(());
                }
            }
        }
    }
    if !batch.is_empty() {
        send(batch)?;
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

    if spec.out_bams.is_empty() {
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
    // The caller coordinates batches. When there is room, reserve another
    // thread for reading and a fixed number for writing, regardless of how
    // many BAM shards are requested. Writers compress BGZF on their own thread.
    let writer_workers = if threads >= 4 {
        (threads / 4).min(spec.out_bams.len())
    } else {
        0
    };
    let reader_workers = usize::from(writer_workers > 0);
    let compute_workers = threads - 1 - reader_workers - writer_workers;
    eprintln!(
        "fqfilter-stream: {threads} thread budget, {reader_workers} dedicated reader(s), \
         {compute_workers} compute worker(s), {writer_workers} dedicated writer(s), {} BAM shard(s)",
        spec.out_bams.len()
    );

    let split = spec.fixed_barcode_split.as_ref();
    let corrector = fixed_barcode_corrector(
        args.split_fixed_barcodes,
        split,
        &spec.groups,
        spec.out_bams.len(),
    )?;
    let mut writers = spec
        .out_bams
        .iter()
        .enumerate()
        .map(|(index, path)| {
            BamOutput::open(
                path,
                split.map(|split| split.out_internal_bams[index].as_path()),
                &header,
                corrector.as_ref(),
                0,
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
    let mut shard_idx = 0;
    let shard_count = writers.len();
    let batch_cap = STREAM_SUB_BATCH_SIZE * compute_workers.max(1);
    let mut consume = |batch: StreamBatch,
                       write: &mut dyn FnMut(usize, Vec<PreparedBamPair>) -> Result<()>|
     -> Result<()> {
        let prepare = |sub: &[_]| {
            process_batch(
                sub,
                &spec.base_definitions,
                &spec.patterns,
                spec.bc_filter,
                spec.umi_filter,
            )
        };
        let outputs = if let Some(pool) = &pool {
            pool.install(|| {
                batch
                    .par_chunks(STREAM_SUB_BATCH_SIZE)
                    .map(prepare)
                    .collect::<Result<Vec<_>>>()
            })?
        } else {
            batch
                .chunks(STREAM_SUB_BATCH_SIZE)
                .map(prepare)
                .collect::<Result<Vec<_>>>()?
        };
        for out in outputs {
            for (bc, cnt) in out.bc_stats {
                *bc_stats.entry(bc).or_insert(0) += cnt;
            }
            q30_counters.merge(&out.q30_counters);
            if !out.records.is_empty() {
                write(shard_idx % shard_count, out.records)?;
                shard_idx += 1;
            }
        }
        Ok(())
    };

    if writer_workers == 0 {
        let mut scratch = BamWriteScratch::default();
        read_stream_batches(&spec, batch_cap, |batch| {
            consume(batch, &mut |shard, records| {
                write_prepared_batch(&mut writers[shard], &mut scratch, records)
            })?;
            Ok(true)
        })?;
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
                let (tx, rx) = mpsc::sync_channel::<(usize, Vec<PreparedBamPair>)>(2);
                shard_txs.push(tx);
                writer_handles.push(scope.spawn(move || -> Result<()> {
                    let mut scratch = BamWriteScratch::default();
                    for (local_shard, records) in rx {
                        write_prepared_batch(&mut group[local_shard], &mut scratch, records)?;
                    }
                    Ok(())
                }));
            }

            let (reader_tx, reader_rx) = mpsc::sync_channel(2);
            let spec = &spec;
            let reader = scope.spawn(move || {
                read_stream_batches(spec, batch_cap, |batch| Ok(reader_tx.send(batch).is_ok()))
            });
            let processing = reader_rx.into_iter().try_for_each(|batch| {
                consume(batch, &mut |shard, records| {
                    shard_txs[shard % writer_workers]
                        .send((shard / writer_workers, records))
                        .map_err(|_| anyhow::anyhow!("fqfilter-stream writer stopped"))
                })
            });
            drop(shard_txs);

            let read_result = reader
                .join()
                .map_err(|_| anyhow::anyhow!("fqfilter-stream reader panicked"))
                .and_then(|result| result);
            let mut write_result = Ok(());
            for handle in writer_handles {
                let result = handle
                    .join()
                    .map_err(|_| anyhow::anyhow!("fqfilter-stream writer panicked"))
                    .and_then(|result| result);
                write_result = write_result.and(result);
            }
            write_result.and(read_result).and(processing)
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
