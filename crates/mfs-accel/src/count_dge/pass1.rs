use std::time::Instant;

use anyhow::Result;
use rayon::prelude::*;
use rust_htslib::bam::Record;
use rustc_hash::FxHashMap;

use crate::dge::UmiKey;
use crate::fc_postprocess::{
    aux_str, fill_alignment_blocks_0based, should_sample_for_coverage, update_coverage_from_bins,
    GeneBodyModels, IntronChromBins,
};

use super::fragment::{
    assign_fragment, for_each_fragment_batch, pick_representative_idx, FragAssignResult,
};
use super::{CountDgeSpec, InputBamSpec};

pub(super) struct Coverage {
    pub(super) bins: [f64; 100],
    pub(super) reads: u64,
    pub(super) fraction: f64,
}

impl Coverage {
    pub(super) fn new(fraction: f64) -> Self {
        Self {
            bins: [0.0; 100],
            reads: 0,
            fraction,
        }
    }

    pub(super) fn observe(
        &mut self,
        record: &Record,
        prefix: &[u8],
        by_tid: &[Option<FxHashMap<i64, Vec<usize>>>],
        models: &GeneBodyModels,
        scratch: &mut Vec<(i64, i64)>,
    ) {
        if record.is_unmapped()
            || !should_sample_for_coverage(record.qname(), prefix, self.fraction)
        {
            return;
        }
        if let Some(Some(chrom_bins)) = by_tid.get(record.tid() as usize) {
            fill_alignment_blocks_0based(record, scratch);
            for (start, end) in scratch.iter_mut() {
                *start += 1;
                *end += 1;
            }
            if update_coverage_from_bins(chrom_bins, scratch, &models.models, &mut self.bins) {
                self.reads += 1;
            }
        }
    }
}

fn coverage_fraction(mapped_reads: u64, target_reads: u64) -> f64 {
    if target_reads == 0 || mapped_reads <= target_reads {
        1.0
    } else {
        target_reads as f64 / mapped_reads as f64
    }
}

pub(super) struct InputPass1State {
    pub(super) read_stats: FxHashMap<String, FxHashMap<&'static str, u64>>,
    pub(super) coverage: Coverage,
    pub(super) read_exon: FxHashMap<usize, FxHashMap<usize, u64>>,
    pub(super) read_intron: FxHashMap<usize, FxHashMap<usize, u64>>,
    pub(super) umi_exon: FxHashMap<usize, FxHashMap<usize, FxHashMap<UmiKey, u64>>>,
    pub(super) umi_intron: FxHashMap<usize, FxHashMap<usize, FxHashMap<UmiKey, u64>>>,
    pub(super) global_umis: FxHashMap<usize, FxHashMap<UmiKey, u64>>,
}

#[allow(clippy::too_many_arguments)]
pub(super) fn run_input_pass1(
    input: &InputBamSpec,
    spec: &CountDgeSpec,
    exon_by_tid: &[Option<IntronChromBins>],
    intron_by_tid: &[Option<IntronChromBins>],
    cov_by_tid: &[Option<FxHashMap<i64, Vec<usize>>>],
    gene_models: &GeneBodyModels,
    bc_to_idx: &FxHashMap<String, usize>,
    gene_to_idx: &FxHashMap<String, usize>,
    io_threads: usize,
) -> Result<InputPass1State> {
    let new_state = || InputPass1State {
        read_stats: FxHashMap::default(),
        coverage: Coverage::new(input.coverage_sample_fraction),
        read_exon: FxHashMap::default(),
        read_intron: FxHashMap::default(),
        umi_exon: FxHashMap::default(),
        umi_intron: FxHashMap::default(),
        global_umis: FxHashMap::default(),
    };

    let mut state = new_state();
    // A barcode has exactly one owner per input. No duplicate UMI tables per thread.
    let shard_count = (rayon::current_num_threads() / spec.inputs.len())
        .clamp(1, 8)
        .min(spec.barcodes.len().max(1));
    let mut shards: Vec<_> = (0..shard_count)
        .map(|_| (new_state(), Vec::<(usize, usize)>::new()))
        .collect();

    let cov_prefix = format!("{}|{}|", spec.coverage_sample_seed, input.source_label);
    let mut cov_blocks: Vec<(i64, i64)> = Vec::with_capacity(16);

    let paired_end = spec.read_layout.eq_ignore_ascii_case("PE");
    let mut mapped_reads = 0;
    let started = Instant::now();
    let accumulate = |state: &mut InputPass1State,
                      rep: &Record,
                      bc_idx: usize,
                      assigned: &FragAssignResult<'_>| {
        let umi_key = aux_str(rep, b"UR")
            .filter(|s| !s.is_empty())
            .map(|s| UmiKey::from_bytes(s.as_bytes()));
        if spec.collect_global_umis {
            if let Some(ref u) = umi_key {
                *state
                    .global_umis
                    .entry(bc_idx)
                    .or_default()
                    .entry(u.clone())
                    .or_insert(0) += 1;
            }
        }

        let Some(gid) = assigned.gene_id.as_deref() else {
            return;
        };
        let primary_gid = gid.split(',').next().unwrap_or(gid);
        let Some(&gene_idx) = gene_to_idx.get(primary_gid) else {
            return;
        };
        let is_intron = match assigned.re_tag {
            Some("N") => true,
            Some("E") => false,
            _ => return,
        };
        if !spec.count_introns && is_intron {
            return;
        }

        let read_target = if is_intron {
            &mut state.read_intron
        } else {
            &mut state.read_exon
        };
        *read_target
            .entry(bc_idx)
            .or_default()
            .entry(gene_idx)
            .or_insert(0) += 1;

        if let Some(u) = umi_key {
            let umi_target = if is_intron {
                &mut state.umi_intron
            } else {
                &mut state.umi_exon
            };
            *umi_target
                .entry(bc_idx)
                .or_default()
                .entry(gene_idx)
                .or_default()
                .entry(u)
                .or_insert(0) += 1;
        }
    };

    let peak_pending =
        for_each_fragment_batch(&input.bam, io_threads, paired_end, false, 4096, |batch| {
            // Keep coverage and count accumulation in original fragment order
            // while distributing the most expensive interval lookups.
            let assignments: Vec<_> = batch
                .par_iter()
                .map_init(Vec::new, |blocks, records| {
                    pick_representative_idx(records).map(|rep_idx| {
                        let assignment = assign_fragment(
                            records,
                            blocks,
                            exon_by_tid,
                            intron_by_tid,
                            input.strand_mode,
                            &spec.read_layout,
                            spec.count_introns,
                            spec.fraction_overlap,
                            spec.allow_multi_overlap,
                        );
                        (rep_idx, assignment)
                    })
                })
                .collect();
            // Keep coverage in fragment order; integer updates are independent.
            for (idx, (records, assignment)) in batch.iter().zip(&assignments).enumerate() {
                if spec.defer_coverage_sampling {
                    mapped_reads += records
                        .iter()
                        .filter(|r| !r.is_unmapped() && (!paired_end || r.is_first_in_template()))
                        .count() as u64;
                }
                let Some((rep_idx, assigned)) = assignment else {
                    continue;
                };
                let rep = &records[*rep_idx];
                let cb = aux_str(rep, b"CB").filter(|s| !s.is_empty());
                let name = cb.unwrap_or("__NO_CB__");
                let stats = if let Some(m) = state.read_stats.get_mut(name) {
                    m
                } else {
                    state.read_stats.entry(name.to_owned()).or_default()
                };
                if cb.is_some() {
                    *stats.entry(assigned.category).or_default() += 1;
                    match input.source_label.as_str() {
                        "UMI" => *stats.entry("UMI_Reads").or_default() += 1,
                        "Internal" => *stats.entry("Internal_Reads").or_default() += 1,
                        _ => {}
                    }
                } else {
                    *stats.entry("Unused BC").or_default() += 1;
                }
                if spec.collect_coverage && !spec.defer_coverage_sampling {
                    state.coverage.observe(
                        rep,
                        cov_prefix.as_bytes(),
                        cov_by_tid,
                        gene_models,
                        &mut cov_blocks,
                    );
                }
                if let Some(&bc) = cb.and_then(|c| bc_to_idx.get(c)) {
                    if !records.iter().all(Record::is_unmapped) {
                        if shard_count == 1 {
                            accumulate(&mut state, rep, bc, assigned);
                        } else {
                            shards[bc % shard_count].1.push((idx, bc));
                        }
                    }
                }
            }
            if shard_count > 1 {
                shards.par_iter_mut().for_each(|(local, items)| {
                    for (idx, bc) in items.drain(..) {
                        let (rep_idx, assigned) = assignments[idx].as_ref().unwrap();
                        accumulate(local, &batch[idx][*rep_idx], bc, assigned);
                    }
                });
            }
            Ok(())
        })?;

    for (local, _) in shards {
        state.read_exon.extend(local.read_exon);
        state.read_intron.extend(local.read_intron);
        state.umi_exon.extend(local.umi_exon);
        state.umi_intron.extend(local.umi_intron);
        state.global_umis.extend(local.global_umis);
    }
    if spec.defer_coverage_sampling {
        state.coverage.fraction = coverage_fraction(mapped_reads, spec.coverage_target_reads);
    }
    eprintln!(
        "count-dge pass 1 ({}): {:.2}s, peak pending mates: {}",
        input.source_label,
        started.elapsed().as_secs_f64(),
        peak_pending
    );
    Ok(state)
}
