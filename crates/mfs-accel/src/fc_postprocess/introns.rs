use std::io::BufRead;
use std::path::Path;

use anyhow::Result;
use rust_htslib::bam::Record;
use rustc_hash::{FxHashMap, FxHashSet};

use super::open_text_reader;

pub(super) const INTRON_BIN_SIZE: i64 = 100_000;

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct IntronEntry {
    pub(crate) start: i64,
    pub(crate) end: i64,
    pub(crate) gene_id: String,
}

pub(crate) fn load_saf_interval_index(
    saf_path: &Path,
) -> Result<FxHashMap<(String, String, i64), Vec<IntronEntry>>> {
    let mut index: FxHashMap<(String, String, i64), Vec<IntronEntry>> = FxHashMap::default();
    if !saf_path.exists() {
        return Ok(index);
    }
    let reader = open_text_reader(saf_path)?;
    for (line_idx, line_res) in reader.lines().enumerate() {
        let line = line_res?;
        if line_idx == 0 && line.starts_with("GeneID\t") {
            continue;
        }
        let mut parts = line.split('\t');
        let raw_gene = parts.next().unwrap_or("").trim();
        let chrom = parts.next().unwrap_or("").trim();
        let start_str = parts.next().unwrap_or("").trim();
        let end_str = parts.next().unwrap_or("").trim();
        let strand = parts.next().unwrap_or(".").trim();
        let strand = if strand.is_empty() { "." } else { strand };

        if raw_gene.is_empty() || chrom.is_empty() {
            continue;
        }
        let gene_id = raw_gene
            .split("__INTRON__")
            .next()
            .unwrap_or("")
            .to_string();
        if gene_id.is_empty() {
            continue;
        }
        let start: i64 = match start_str.parse::<i64>() {
            Ok(v) => v - 1,
            Err(_) => continue,
        };
        let end: i64 = match end_str.parse::<i64>() {
            Ok(v) => v,
            Err(_) => continue,
        };
        if start < end {
            let first_bin = start.div_euclid(INTRON_BIN_SIZE);
            let last_bin = (end - 1).div_euclid(INTRON_BIN_SIZE);
            for bin_id in first_bin..=last_bin {
                index
                    .entry((chrom.to_string(), strand.to_string(), bin_id))
                    .or_default()
                    .push(IntronEntry {
                        start,
                        end,
                        gene_id: gene_id.clone(),
                    });
            }
        }
    }

    for entries in index.values_mut() {
        entries.sort();
        entries.dedup();
    }
    Ok(index)
}

pub(crate) type IntronChromBins = [FxHashMap<i64, Vec<IntronEntry>>; 3];

pub(crate) fn strand_slot(strand: &str) -> usize {
    match strand {
        "+" => 0,
        "-" => 1,
        _ => 2,
    }
}

pub(crate) fn effective_intron_is_reverse(record: &Record) -> bool {
    let is_rev = record.is_reverse();
    if record.is_paired() && record.is_last_in_template() {
        !is_rev
    } else {
        is_rev
    }
}

pub(crate) fn candidate_intron_strand_slots(
    strand_mode: i32,
    is_reverse: bool,
) -> &'static [usize] {
    match strand_mode {
        1 => {
            if is_reverse {
                &[1]
            } else {
                &[0]
            }
        }
        2 => {
            if is_reverse {
                &[0]
            } else {
                &[1]
            }
        }
        _ => &[0, 1, 2],
    }
}

pub(crate) fn best_intron_assignment_from_bins(
    chrom_bins: &IntronChromBins,
    blocks: &[(i64, i64)],
    strand_mode: i32,
    is_reverse: bool,
) -> (Option<String>, &'static str) {
    if blocks.is_empty() {
        return (None, "Intergenic");
    }

    let mut overlaps: FxHashMap<&str, i64> = FxHashMap::default();
    let slots = candidate_intron_strand_slots(strand_mode, is_reverse);

    if blocks.len() == 1 {
        let (block_start, block_end) = blocks[0];
        let first_bin = block_start.div_euclid(INTRON_BIN_SIZE);
        let last_bin = (block_end - 1).div_euclid(INTRON_BIN_SIZE);
        if first_bin == last_bin {
            for &slot in slots {
                if let Some(entries) = chrom_bins[slot].get(&first_bin) {
                    for entry in entries {
                        let ov = block_end.min(entry.end) - block_start.max(entry.start);
                        if ov > 0 {
                            *overlaps.entry(entry.gene_id.as_str()).or_insert(0) += ov;
                        }
                    }
                }
            }
        } else {
            let mut seen: FxHashSet<(usize, i64, i64, &str)> = FxHashSet::default();
            for &slot in slots {
                for bin_id in first_bin..=last_bin {
                    if let Some(entries) = chrom_bins[slot].get(&bin_id) {
                        for entry in entries {
                            if !seen.insert((slot, entry.start, entry.end, entry.gene_id.as_str()))
                            {
                                continue;
                            }
                            let ov = block_end.min(entry.end) - block_start.max(entry.start);
                            if ov > 0 {
                                *overlaps.entry(entry.gene_id.as_str()).or_insert(0) += ov;
                            }
                        }
                    }
                }
            }
        }
    } else {
        let mut seen: FxHashSet<(usize, i64, i64, &str, i64, i64)> = FxHashSet::default();
        for &slot in slots {
            for &(block_start, block_end) in blocks {
                let first_bin = block_start.div_euclid(INTRON_BIN_SIZE);
                let last_bin = (block_end - 1).div_euclid(INTRON_BIN_SIZE);
                for bin_id in first_bin..=last_bin {
                    if let Some(entries) = chrom_bins[slot].get(&bin_id) {
                        for entry in entries {
                            if !seen.insert((
                                slot,
                                entry.start,
                                entry.end,
                                entry.gene_id.as_str(),
                                block_start,
                                block_end,
                            )) {
                                continue;
                            }
                            let ov = block_end.min(entry.end) - block_start.max(entry.start);
                            if ov > 0 {
                                *overlaps.entry(entry.gene_id.as_str()).or_insert(0) += ov;
                            }
                        }
                    }
                }
            }
        }
    }

    if overlaps.is_empty() {
        return (None, "Intergenic");
    }
    if overlaps.len() == 1 {
        let gene = overlaps.into_keys().next().map(str::to_string);
        return (gene, "Intron");
    }

    let mut ranked: Vec<(&str, i64)> = overlaps.into_iter().collect();
    ranked.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(b.0)));
    if ranked[0].1 == ranked[1].1 {
        return (None, "Ambiguity");
    }
    (Some(ranked[0].0.to_string()), "Intron")
}

#[cfg(test)]
pub(super) fn best_intron_assignment(
    chrom: &str,
    blocks: &[(i64, i64)],
    strand_mode: i32,
    is_reverse: bool,
    intron_index: &FxHashMap<(String, String, i64), Vec<IntronEntry>>,
) -> (Option<String>, &'static str) {
    if blocks.is_empty() || intron_index.is_empty() {
        return (None, "Intergenic");
    }
    let mut bins: IntronChromBins = Default::default();
    for ((c, s, bin_id), entries) in intron_index {
        if c == chrom {
            bins[strand_slot(s)].insert(*bin_id, entries.clone());
        }
    }
    best_intron_assignment_from_bins(&bins, blocks, strand_mode, is_reverse)
}
