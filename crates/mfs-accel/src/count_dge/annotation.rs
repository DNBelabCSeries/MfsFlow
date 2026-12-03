use std::io::BufRead;
use std::path::Path;

use anyhow::{bail, Context, Result};
use rust_htslib::bam::{Header, Read as BamRead, Reader};
use rustc_hash::FxHashMap;

use crate::fc_postprocess::{
    merge_half_open_intervals, open_text_reader, strand_slot, IntronChromBins, IntronEntry,
};

use crate::feature_counts::BIN_SIZE;

type SafByChrom = FxHashMap<(String, String, i64), Vec<IntronEntry>>;

pub(super) fn load_saf_intervals(path: &Path, strip_intron_suffix: bool) -> Result<SafByChrom> {
    let mut intervals: FxHashMap<(String, String, String), Vec<(i64, i64)>> = FxHashMap::default();
    let reader = open_text_reader(path)?;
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
        let strand = parts.next().unwrap_or("").trim();
        if raw_gene.is_empty() || chrom.is_empty() {
            continue;
        }
        let gene_id = if strip_intron_suffix {
            raw_gene.split("__INTRON__").next().unwrap_or(raw_gene)
        } else {
            raw_gene
        };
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
            intervals
                .entry((chrom.to_owned(), strand.to_owned(), gene_id.to_owned()))
                .or_default()
                .push((start, end));
        }
    }

    let mut index = SafByChrom::default();
    for ((chrom, strand, gene_id), blocks) in intervals {
        let blocks = if strip_intron_suffix {
            blocks
        } else {
            merge_half_open_intervals(blocks)
        };
        for (start, end) in blocks {
            let first_bin = start.div_euclid(BIN_SIZE);
            let last_bin = (end - 1).div_euclid(BIN_SIZE);
            for bin in first_bin..=last_bin {
                index
                    .entry((chrom.clone(), strand.clone(), bin))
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

pub(super) fn build_tid_interval_table(
    by_chrom: SafByChrom,
    tid_by_name: &FxHashMap<&str, usize>,
    num_tids: usize,
) -> Vec<Option<IntronChromBins>> {
    let mut table: Vec<Option<IntronChromBins>> = (0..num_tids).map(|_| None).collect();
    for ((chrom, strand, bin_id), entries) in by_chrom {
        if let Some(&tid) = tid_by_name.get(chrom.as_str()) {
            let slot = strand_slot(&strand);
            let bins = table[tid].get_or_insert_with(Default::default);
            bins[slot].insert(bin_id, entries);
        }
    }
    table
}

pub(super) fn load_star_bam_header(
    inputs: &[super::InputBamSpec],
) -> Result<(Header, Vec<String>)> {
    let primary_input = &inputs[0].bam;
    let reader = Reader::from_path(primary_input)
        .with_context(|| format!("Failed to open STAR BAM {}", primary_input.display()))?;
    let header_view = reader.header();
    let header = Header::from_template(header_view);
    let target_names: Vec<String> = (0..header_view.target_count())
        .map(|tid| String::from_utf8_lossy(header_view.tid2name(tid)).into_owned())
        .collect();
    for input in &inputs[1..] {
        let other = Reader::from_path(&input.bam)
            .with_context(|| format!("Failed to open STAR BAM {}", input.bam.display()))?;
        let other_header = other.header();
        let matches = header_view.target_count() == other_header.target_count()
            && (0..header_view.target_count()).all(|tid| {
                header_view.tid2name(tid) == other_header.tid2name(tid)
                    && header_view.target_len(tid) == other_header.target_len(tid)
            });
        if !matches {
            bail!(
                "BAM reference dictionary mismatch: {} and {} must have identical reference names, lengths, and order",
                primary_input.display(),
                input.bam.display()
            );
        }
    }
    drop(reader);

    Ok((header, target_names))
}
