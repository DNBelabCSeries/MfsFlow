use std::time::Instant;

use anyhow::Result;
use rayon::prelude::*;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{Record, Writer};
use rustc_hash::FxHashMap;

use crate::dge::{CorrectionMap, UmiKey};
use crate::fc_postprocess::{aux_str, set_string_tag, GeneBodyModels, IntronChromBins};

use super::fragment::{assign_fragment, for_each_fragment_batch, pick_representative_idx};
use super::pass1::Coverage;
use super::writeback_timing::WritebackTiming;
use super::{CountDgeSpec, InputBamSpec};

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

fn resolve_ub_for_record(
    record: &Record,
    bc_to_idx: &FxHashMap<String, usize>,
    gene_to_idx: &FxHashMap<String, usize>,
    correction_map: &CorrectionMap,
    ham_dist: usize,
) -> (Option<String>, bool) {
    let raw_umi = aux_str(record, b"UR").or_else(|| aux_str(record, b"UB"));
    let raw_umi = match raw_umi {
        Some(u) if !u.is_empty() => u,
        _ => return (None, false),
    };
    if ham_dist == 0 {
        return (Some(raw_umi.to_string()), true);
    }
    let Some(&bc) = aux_str(record, b"CB").and_then(|b| bc_to_idx.get(b)) else {
        return (Some(raw_umi.to_string()), false);
    };
    let Some(&gene) = aux_str(record, b"GX").and_then(|g| gene_to_idx.get(g)) else {
        return (Some(raw_umi.to_string()), false);
    };
    if let Some(bc_map) = correction_map.get(&bc) {
        if let Some(gene_map) = bc_map.get(&gene) {
            let key = UmiKey::from_bytes(raw_umi.as_bytes());
            if let Some(parent) = gene_map.get(&key) {
                return (
                    Some(String::from_utf8_lossy(parent.as_slice()).into_owned()),
                    true,
                );
            }
            return (Some(raw_umi.to_string()), true);
        }
    }
    (Some(raw_umi.to_string()), false)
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

        for rec in records.iter_mut() {
            set_string_tag(rec, b"XS", assigned.exon_status)?;
            if assigned.exon_status == "Assigned" {
                if let Some(genes) = assigned.gene_id.as_deref() {
                    set_string_tag(rec, b"XT", genes)?;
                    let _ = rec.remove_aux(b"XN");
                    rec.push_aux(b"XN", Aux::I32(genes.split(',').count() as i32))?;
                }
            }
            let category = assigned.category_for(rec);
            if category == assigned.category {
                if let Some(gid) = primary_gid {
                    set_string_tag(rec, b"GX", gid)?;
                }
                if let Some(re) = assigned.re_tag {
                    set_string_tag(rec, b"RE", re)?;
                }
            } else if category == "Intergenic" {
                set_string_tag(rec, b"RE", "I")?;
            }
            if !input.source_label.is_empty() {
                set_string_tag(rec, b"SR", &input.source_label)?;
            }
            if category == assigned.category {
                if let Some(gn) = gn_val {
                    set_string_tag(rec, b"GN", gn)?;
                }
            }

            let (final_umi, keep_ub) = resolve_ub_for_record(
                rec,
                self.bc_to_idx,
                self.gene_to_idx,
                self.correction_map,
                self.spec.ham_dist,
            );
            if let Some(umi) = final_umi {
                let _ = rec.remove_aux(b"UB");
                if keep_ub {
                    rec.push_aux(b"UB", Aux::String(&umi))?;
                }
            }
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn write_source(
        &self,
        input: &InputBamSpec,
        writer: &mut Writer,
        io_threads: usize,
        pool: Option<&rayon::ThreadPool>,
        coverage: &mut Coverage,
        profile: bool,
    ) -> Result<()> {
        let prefix = format!("{}|{}|", self.spec.coverage_sample_seed, input.source_label);
        let mut blocks = Vec::with_capacity(2);
        let mut cov_blocks = Vec::with_capacity(16);
        let started = Instant::now();
        let mut timing = profile.then(WritebackTiming::default);

        let prepare =
            |scratch: &mut Vec<Vec<(i64, i64)>>, records: &mut Vec<Record>| -> Result<()> {
                if !records[0].is_secondary() && !records[0].is_supplementary() {
                    self.prepare_tags(input, records, scratch)?;
                }
                Ok(())
            };
        let peak_pending = for_each_fragment_batch(
            &input.bam,
            io_threads,
            self.spec.read_layout.eq_ignore_ascii_case("PE"),
            true,
            4096,
            |batch| {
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

                // Consume batches in order even when tag preparation runs in parallel.
                let write_started = timing.as_ref().map(|_| Instant::now());
                for records in batch.iter() {
                    for record in records {
                        writer.write(record)?;
                    }
                }
                if let (Some(timing), Some(start)) = (&mut timing, write_started) {
                    timing.write += start.elapsed();
                }
                Ok(())
            },
        )?;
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
