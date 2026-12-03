use std::collections::BTreeMap;

use anyhow::{Context, Result};
use rust_htslib::bam::{Read as BamRead, Reader, Record, Writer};
use rustc_hash::FxHashMap;
use serde::Serialize;

use super::coverage::{should_sample_for_coverage, update_coverage_from_bins};
use super::introns::{
    best_intron_assignment_from_bins, effective_intron_is_reverse, IntronChromBins,
};
use super::pairing::{
    displaced_fragment_calls, eligible_mate, fragment_call, mate_key, visit_intronic_pairs,
    IntronCall,
};
use super::record::{
    aux_str, choose_assignment_from_xt, fill_alignment_blocks_0based, is_pair_representative,
    normalize_read_category, set_string_tag,
};
use super::{FcPostprocessArgs, GeneModel};

#[derive(Debug, Serialize)]
pub(super) struct PostprocessStats {
    read_stats: BTreeMap<String, BTreeMap<String, u64>>,
    coverage: Vec<f64>,
    coverage_reads: u64,
}

pub(super) fn process_records(
    args: &FcPostprocessArgs,
    reader: &mut Reader,
    mut writer: Writer,
    intron_by_tid: &[Option<IntronChromBins>],
    cov_by_tid: &[Option<FxHashMap<i64, Vec<usize>>>],
    gene_map: &FxHashMap<String, String>,
    gene_models: &[GeneModel],
) -> Result<PostprocessStats> {
    let cov_prefix = format!("{}|{}|", args.coverage_sample_seed, args.source_label);
    let mut read_stats_fast: FxHashMap<String, FxHashMap<&'static str, u64>> = FxHashMap::default();
    let mut cov_arr = [0.0f64; 100];
    let mut cov_count: u64 = 0;
    let mut blocks_buf: Vec<(i64, i64)> = Vec::with_capacity(16);

    let mut process = |record: &mut Record, fragment: Option<&IntronCall>| -> Result<()> {
        blocks_buf.clear();
        let mut blocks_parsed = false;

        let (gene_id, re_tag, assigned_category) = choose_assignment_from_xt(record);
        let mut final_gene_id = gene_id
            .clone()
            .or_else(|| aux_str(record, b"GX").map(str::to_string));
        let category: &'static str;

        if let (Some(gid), Some(re), Some(cat)) = (gene_id, re_tag, assigned_category) {
            set_string_tag(record, b"GX", &gid)?;
            set_string_tag(record, b"RE", re)?;
            category = cat;
        } else {
            let xs_val = aux_str(record, b"XS");
            let status_suffix = xs_val.and_then(|v| v.strip_prefix("Unassigned_"));

            if matches!(status_suffix, Some("NoFeatures") | Some("Ambiguity")) {
                let (intron_gene, intron_cat) = if let Some(call) = fragment {
                    call.clone()
                } else if !record.is_unmapped() {
                    let tid = record.tid();
                    if tid >= 0 {
                        if let Some(Some(chrom_bins)) = intron_by_tid.get(tid as usize) {
                            fill_alignment_blocks_0based(record, &mut blocks_buf);
                            blocks_parsed = true;
                            best_intron_assignment_from_bins(
                                chrom_bins,
                                &blocks_buf,
                                args.strand_mode,
                                effective_intron_is_reverse(record),
                            )
                        } else {
                            (None, "Intergenic")
                        }
                    } else {
                        (None, "Intergenic")
                    }
                } else {
                    (None, "Intergenic")
                };

                if let Some(igene) = intron_gene {
                    set_string_tag(record, b"GX", &igene)?;
                    set_string_tag(record, b"RE", "N")?;
                    final_gene_id = Some(igene);
                    category = "Intron";
                } else if intron_cat == "Ambiguity" || status_suffix == Some("Ambiguity") {
                    category = "Ambiguity";
                } else {
                    set_string_tag(record, b"RE", "I")?;
                    category = "Intergenic";
                }
            } else if record.is_unmapped() {
                category = "Unmapped";
            } else if let Some(v) = xs_val {
                if v.contains("Unassigned_") {
                    category = normalize_read_category(&v.replace("Unassigned_", ""));
                } else {
                    category = "Other_Unassigned";
                }
            } else {
                category = "Other_Unassigned";
            }
        }

        if !args.source_label.is_empty() {
            set_string_tag(record, b"SR", &args.source_label)?;
        }

        if let Some(ref fgid) = final_gene_id {
            if !gene_map.is_empty() {
                let gname = gene_map.get(fgid).map(String::as_str).unwrap_or(fgid);
                set_string_tag(record, b"GN", gname)?;
            }
        }

        if is_pair_representative(record) {
            let cb_opt = aux_str(record, b"CB").filter(|s| !s.is_empty());
            if let Some(cb) = cb_opt {
                let entry = if let Some(m) = read_stats_fast.get_mut(cb) {
                    m
                } else {
                    read_stats_fast.entry(cb.to_string()).or_default()
                };
                *entry.entry(category).or_insert(0) += 1;
                if args.source_label == "UMI" {
                    *entry.entry("UMI_Reads").or_insert(0) += 1;
                } else if args.source_label == "Internal" {
                    *entry.entry("Internal_Reads").or_insert(0) += 1;
                }
            } else {
                let entry = read_stats_fast.entry("__NO_CB__".to_string()).or_default();
                *entry.entry("Unused BC").or_insert(0) += 1;
            }

            if args.collect_coverage
                && !gene_models.is_empty()
                && !record.is_unmapped()
                && should_sample_for_coverage(
                    record.qname(),
                    cov_prefix.as_bytes(),
                    args.coverage_sample_fraction,
                )
            {
                let tid = record.tid();
                if tid >= 0 {
                    if let Some(Some(chrom_bins)) = cov_by_tid.get(tid as usize) {
                        if !blocks_parsed {
                            fill_alignment_blocks_0based(record, &mut blocks_buf);
                        }
                        for b in &mut blocks_buf {
                            b.0 += 1;
                            b.1 += 1;
                        }
                        if update_coverage_from_bins(
                            chrom_bins,
                            &blocks_buf,
                            gene_models,
                            &mut cov_arr,
                        ) {
                            cov_count += 1;
                        }
                    }
                }
            }
        }

        writer
            .write(record)
            .context("Failed to write processed BAM record")?;
        Ok(())
    };

    if intron_by_tid.iter().any(Option::is_some) {
        let mut displaced = None;
        visit_intronic_pairs(reader, |first, adjacent| {
            if let Some(second) = adjacent {
                let call = fragment_call(first, second, intron_by_tid, args.strand_mode);
                process(first, Some(&call))?;
                process(second, Some(&call))
            } else if eligible_mate(first) {
                if displaced.is_none() {
                    displaced = Some(displaced_fragment_calls(
                        &args.input,
                        intron_by_tid,
                        args.strand_mode,
                    )?);
                }
                let call = displaced
                    .as_ref()
                    .and_then(|calls| calls.get(&mate_key(first)));
                process(first, call)
            } else {
                process(first, None)
            }
        })?;
    } else {
        let mut record = Record::new();
        while let Some(res) = reader.read(&mut record) {
            res.context("Error reading BAM record")?;
            process(&mut record, None)?;
        }
    }

    drop(writer);

    let read_stats: BTreeMap<String, BTreeMap<String, u64>> = read_stats_fast
        .into_iter()
        .map(|(cb, m)| {
            let inner = m.into_iter().map(|(k, v)| (k.to_string(), v)).collect();
            (cb, inner)
        })
        .collect();

    Ok(PostprocessStats {
        read_stats,
        coverage: cov_arr.to_vec(),
        coverage_reads: cov_count,
    })
}
