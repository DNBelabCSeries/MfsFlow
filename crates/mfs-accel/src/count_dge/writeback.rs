use std::sync::mpsc;
use std::time::Instant;

use anyhow::Result;
use rayon::prelude::*;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{Record, Writer};
use rustc_hash::FxHashMap;

use crate::dge::{CorrectionMap, UmiKey};
use crate::fc_postprocess::{aux_str, set_string_tag, GeneBodyModels, IntronChromBins};

use super::fragment::{
    assign_fragment, for_each_fragment, for_each_fragment_batch, pick_representative_idx,
};
use super::pass1::Coverage;
use super::writeback_timing::WritebackTiming;
use super::{CountDgeSpec, InputBamSpec};

const WRITEBACK_BATCH_SIZE: usize = 4096;
const WRITEBACK_CHANNEL_BOUND: usize = 2;

pub(super) trait BamRecordSink: Send {
    fn write_record(&mut self, record: &Record) -> Result<()>;
}

impl BamRecordSink for Writer {
    fn write_record(&mut self, record: &Record) -> Result<()> {
        self.write(record)?;
        Ok(())
    }
}

pub(super) struct WritebackTagger<'a> {
    pub(super) spec: &'a CountDgeSpec,
    pub(super) exon_by_tid: &'a [Option<IntronChromBins>],
    pub(super) intron_by_tid: &'a [Option<IntronChromBins>],
    pub(super) gene_map: &'a FxHashMap<String, String>,
    pub(super) bc_to_idx: &'a FxHashMap<String, usize>,
    pub(super) gene_to_idx: &'a FxHashMap<String, usize>,
    pub(super) correction_map: &'a CorrectionMap,
    pub(super) cov_by_tid: &'a [Option<FxHashMap<i64, Vec<usize>>>],
    pub(super) gene_models: &'a GeneBodyModels,
}

fn remove_tag_if_present(rec: &mut Record, tag: &[u8; 2]) {
    if rec.aux(tag).is_ok() {
        let _ = rec.remove_aux(tag);
    }
}

fn apply_ub_bytes(rec: &mut Record, target: Option<&[u8]>) -> Result<()> {
    match target {
        Some(bytes) => {
            if let Ok(s) = std::str::from_utf8(bytes) {
                if aux_str(rec, b"UB") != Some(s) {
                    let _ = rec.remove_aux(b"UB");
                    rec.push_aux(b"UB", Aux::String(s))?;
                }
            }
        }
        None => {
            if rec.aux(b"UB").is_ok() {
                let _ = rec.remove_aux(b"UB");
            }
        }
    }
    Ok(())
}

impl WritebackTagger<'_> {
    fn prepare_tags(
        &self,
        input: &InputBamSpec,
        records: &mut [Record],
        blocks: &mut Vec<Vec<(i64, i64)>>,
    ) -> Result<()> {
        let assigned = assign_fragment(
            records,
            blocks,
            self.exon_by_tid,
            self.intron_by_tid,
            input.strand_mode,
            &self.spec.read_layout,
            self.spec.count_introns,
            self.spec.fraction_overlap,
            self.spec.allow_multi_overlap,
        );
        let primary_gid = assigned
            .gene_id
            .as_deref()
            .map(|gid| gid.split(',').next().unwrap_or(gid));
        let gn_val =
            primary_gid.and_then(|gid| self.gene_map.get(gid).map(String::as_str).or(Some(gid)));
        let gene_idx = primary_gid.and_then(|gid| self.gene_to_idx.get(gid).copied());

        // Cache CB and UMI lookup across mates of the same fragment.
        let mut cached_cb = None;
        let mut cached_umi: Option<(UmiKey, Vec<u8>)> = None;

        for rec in records.iter_mut() {
            set_string_tag(rec, b"XS", assigned.exon_status)?;
            if assigned.exon_status == "Assigned" {
                if let Some(genes) = assigned.gene_id.as_deref() {
                    set_string_tag(rec, b"XT", genes)?;
                    let _ = rec.remove_aux(b"XN");
                    rec.push_aux(b"XN", Aux::I32(genes.split(',').count() as i32))?;
                } else {
                    remove_tag_if_present(rec, b"XT");
                    remove_tag_if_present(rec, b"XN");
                }
            } else {
                remove_tag_if_present(rec, b"XT");
                remove_tag_if_present(rec, b"XN");
            }
            if let Some(gid) = primary_gid {
                set_string_tag(rec, b"GX", gid)?;
            } else {
                remove_tag_if_present(rec, b"GX");
            }
            if let Some(re) = assigned.re_tag {
                set_string_tag(rec, b"RE", re)?;
            } else {
                remove_tag_if_present(rec, b"RE");
            }
            if !input.source_label.is_empty() {
                set_string_tag(rec, b"SR", &input.source_label)?;
            }
            if let Some(gn) = gn_val {
                set_string_tag(rec, b"GN", gn)?;
            } else {
                remove_tag_if_present(rec, b"GN");
            }

            let raw_umi = match aux_str(rec, b"UR").or_else(|| aux_str(rec, b"UB")) {
                Some(u) if !u.is_empty() => u,
                _ => continue,
            };
            if self.spec.ham_dist == 0 {
                if aux_str(rec, b"UB") != Some(raw_umi) {
                    let bytes = raw_umi.as_bytes().to_vec();
                    apply_ub_bytes(rec, Some(&bytes))?;
                }
                continue;
            }
            let bc = aux_str(rec, b"CB")
                .and_then(|cb| self.bc_to_idx.get(cb))
                .copied();
            if cached_cb.as_ref().map(|(id, _)| *id) != Some(bc) {
                let table = bc
                    .and_then(|id| self.correction_map.get(&id))
                    .and_then(|genes| gene_idx.and_then(|g| genes.get(&g)));
                cached_cb = Some((bc, table));
                cached_umi = None;
            }
            if let Some(table) = cached_cb.and_then(|(_, t)| t) {
                let key = UmiKey::from_bytes(raw_umi.as_bytes());
                if !cached_umi.as_ref().is_some_and(|(k, _)| *k == key) {
                    let bytes = table
                        .get(&key)
                        .map(UmiKey::to_bytes)
                        .unwrap_or_else(|| raw_umi.as_bytes().to_vec());
                    cached_umi = Some((key, bytes));
                }
                apply_ub_bytes(rec, cached_umi.as_ref().map(|(_, bytes)| bytes.as_slice()))?;
            } else {
                apply_ub_bytes(rec, None)?;
            }
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn write_source(
        &self,
        input: &InputBamSpec,
        sink: &mut impl BamRecordSink,
        io_threads: usize,
        pool: Option<&rayon::ThreadPool>,
        coverage: &mut Coverage,
        pipeline: bool,
        profile: bool,
    ) -> Result<()> {
        let prefix = format!("{}|{}|", self.spec.coverage_sample_seed, input.source_label);
        let mut blocks = Vec::with_capacity(2);
        let mut cov_blocks = Vec::with_capacity(16);
        let started = Instant::now();
        let mut timing = profile.then(WritebackTiming::default);
        let paired_end = self.spec.read_layout.eq_ignore_ascii_case("PE");

        let prepare =
            |scratch: &mut Vec<Vec<(i64, i64)>>, records: &mut Vec<Record>| -> Result<()> {
                if !records[0].is_secondary() && !records[0].is_supplementary() {
                    self.prepare_tags(input, records, scratch)?;
                }
                Ok(())
            };

        let mut tag_batch = |batch: &mut [Vec<Record>]| -> Result<()> {
            let prepare_started = timing.as_ref().map(|_| Instant::now());
            if let Some(pool) = pool {
                pool.install(|| batch.par_iter_mut().try_for_each_init(Vec::new, prepare))?;
            } else {
                for records in batch.iter_mut() {
                    prepare(&mut blocks, records)?;
                }
            }
            if self.spec.defer_coverage_sampling {
                // Keep floating-point coverage accumulation in input order.
                for records in batch.iter() {
                    if records[0].is_secondary() || records[0].is_supplementary() {
                        continue;
                    }
                    if let Some(rep_idx) = pick_representative_idx(records) {
                        coverage.observe(
                            &records[rep_idx],
                            prefix.as_bytes(),
                            self.cov_by_tid,
                            self.gene_models,
                            &mut cov_blocks,
                        );
                    }
                }
            }
            if let (Some(timing), Some(start)) = (&mut timing, prepare_started) {
                timing.prepare += start.elapsed();
                timing.fragments += batch.len();
                timing.records += batch.iter().map(Vec::len).sum::<usize>();
            }
            Ok(())
        };

        let mut read_time = std::time::Duration::ZERO;
        let mut write_time = std::time::Duration::ZERO;
        let mut read_wait = std::time::Duration::ZERO;
        let mut write_wait = std::time::Duration::ZERO;
        let peak_pending = if !pipeline {
            let mut last = started;
            for_each_fragment_batch(
                &input.bam,
                io_threads,
                paired_end,
                true,
                WRITEBACK_BATCH_SIZE,
                |batch| {
                    if profile {
                        read_time += last.elapsed();
                    }
                    tag_batch(batch)?;
                    let start = profile.then(Instant::now);
                    for rec in batch.iter().flatten() {
                        sink.write_record(rec)?;
                    }
                    if let Some(t) = start {
                        write_time += t.elapsed();
                        last = Instant::now();
                    }
                    Ok(())
                },
            )?
        } else {
            std::thread::scope(|scope| -> Result<usize> {
                let (raw_tx, raw_rx) =
                    mpsc::sync_channel::<Vec<Vec<Record>>>(WRITEBACK_CHANNEL_BOUND);
                let (tagged_tx, tagged_rx) =
                    mpsc::sync_channel::<Vec<Vec<Record>>>(WRITEBACK_CHANNEL_BOUND);
                let (recycle_tx, recycle_rx) =
                    mpsc::sync_channel::<Vec<Vec<Record>>>(WRITEBACK_CHANNEL_BOUND * 2 + 2);

                let reader_handle = scope.spawn(move || -> Result<_> {
                    let mut batch = Vec::with_capacity(WRITEBACK_BATCH_SIZE);
                    let mut used = 0usize;
                    let take_batch = || {
                        recycle_rx
                            .try_recv()
                            .unwrap_or_else(|_| Vec::with_capacity(WRITEBACK_BATCH_SIZE))
                    };
                    let start = Instant::now();
                    let mut blocked = std::time::Duration::ZERO;
                    let peak =
                        for_each_fragment(&input.bam, io_threads, paired_end, true, |records| {
                            if used == batch.len() {
                                batch.push(Vec::new());
                            }
                            let slot = &mut batch[used];
                            slot.resize_with(records.len(), Record::new);
                            for (dest, record) in slot.iter_mut().zip(records) {
                                std::mem::swap(dest, record);
                            }
                            used += 1;
                            if used == WRITEBACK_BATCH_SIZE {
                                let full_batch = std::mem::replace(&mut batch, take_batch());
                                used = 0;
                                let wait = profile.then(Instant::now);
                                raw_tx
                                    .send(full_batch)
                                    .map_err(|_| anyhow::anyhow!("Pass 2 tagging stopped"))?;
                                if let Some(t) = wait {
                                    blocked += t.elapsed();
                                }
                            }
                            Ok(())
                        })?;
                    if used > 0 {
                        batch.truncate(used);
                        let wait = profile.then(Instant::now);
                        raw_tx
                            .send(batch)
                            .map_err(|_| anyhow::anyhow!("Pass 2 tagging stopped"))?;
                        if let Some(t) = wait {
                            blocked += t.elapsed();
                        }
                    }
                    Ok((peak, start.elapsed().saturating_sub(blocked), blocked))
                });

                let writer_handle = scope.spawn(move || -> Result<std::time::Duration> {
                    let mut write_elapsed = std::time::Duration::ZERO;
                    for batch in tagged_rx {
                        let write_started = profile.then(Instant::now);
                        for records in &batch {
                            for record in records {
                                sink.write_record(record)?;
                            }
                        }
                        if let Some(t) = write_started {
                            write_elapsed += t.elapsed();
                        }
                        // Reuse Record buffers via the reader’s swaps.
                        let _ = recycle_tx.try_send(batch);
                    }
                    Ok(write_elapsed)
                });

                let tag_res: Result<()> = (|| {
                    for mut batch in raw_rx {
                        tag_batch(&mut batch)?;
                        let start = profile.then(Instant::now);
                        if tagged_tx.send(batch).is_err() {
                            anyhow::bail!("Pass 2 writer stopped");
                        }
                        if let Some(t) = start {
                            write_wait += t.elapsed();
                        }
                    }
                    Ok(())
                })();
                drop(tagged_tx);
                let writer_res = writer_handle
                    .join()
                    .map_err(|_| anyhow::anyhow!("Pass 2 writer thread panicked"))?;
                let reader_res = reader_handle
                    .join()
                    .map_err(|_| anyhow::anyhow!("Pass 2 reader thread panicked"))?;
                write_time = writer_res?;
                tag_res?;
                let (peak, read, wait) = reader_res?;
                read_time = read;
                read_wait = wait;
                Ok(peak)
            })?
        };
        if let Some(t) = &mut timing {
            t.write = write_time;
            t.read = read_time;
            t.read_wait = read_wait;
            t.write_wait = write_wait;
        }
        let elapsed = started.elapsed();
        if let Some(timing) = timing {
            timing.report(&input.source_label, elapsed);
        }
        eprintln!(
            "count-dge UB writeback ({}): {:.2}s, peak pending mates: {}",
            input.source_label,
            elapsed.as_secs_f64(),
            peak_pending,
        );
        Ok(())
    }
}
