use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use blake2::digest::consts::U8;
use blake2::{Blake2b, Digest};
use clap::Args;
use flate2::read::GzDecoder;
use rust_htslib::bam::record::{Aux, Cigar};
use rust_htslib::bam::{CompressionLevel, Header, Read as BamRead, Reader, Record, Writer};
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Serialize;

const GENEBODY_BIN_SIZE: i64 = 100_000;
const INTRON_BIN_SIZE: i64 = 100_000;

type Blake2b64 = Blake2b<U8>;

#[derive(Args, Debug, Clone)]
pub struct FcPostprocessArgs {
    /// Input featureCounts BAM file
    #[arg(long)]
    pub input: PathBuf,

    /// Output processed BAM file
    #[arg(long)]
    pub output: PathBuf,

    /// Output JSON path for read_stats and coverage
    #[arg(long)]
    pub stats_out: PathBuf,

    /// Source label (e.g. UMI or Internal)
    #[arg(long)]
    pub source_label: String,

    /// Strand mode (0=unstranded, 1=stranded, 2=reversely stranded)
    #[arg(long, default_value_t = 0)]
    pub strand_mode: i32,

    /// Optional intron SAF file for hybrid intron assignment
    #[arg(long)]
    pub intron_saf: Option<PathBuf>,

    /// Optional GTF file for gene_name mapping and gene-body coverage
    #[arg(long)]
    pub gtf: Option<PathBuf>,

    /// Enable gene-body coverage calculation
    #[arg(long, default_value_t = false)]
    pub collect_coverage: bool,

    /// Deterministic sampling fraction for gene-body coverage
    #[arg(long, default_value_t = 1.0)]
    pub coverage_sample_fraction: f64,

    /// Seed for deterministic gene-body coverage sampling
    #[arg(long, default_value_t = 42)]
    pub coverage_sample_seed: i64,

    /// BAM reader/writer thread count
    #[arg(long, default_value_t = 4)]
    pub threads: usize,
}

#[derive(Debug, Clone)]
struct GeneModel {
    gene_id: String,
    strand: String,
    length: i64,
    exon_offsets: Vec<(i64, i64, i64)>,
    bin_bounds: [(i64, i64); 100],
}

#[derive(Debug, Default)]
struct GeneBodyModels {
    models: Vec<GeneModel>,
    index: FxHashMap<(String, i64), Vec<usize>>,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct IntronEntry {
    start: i64,
    end: i64,
    gene_id: String,
}

#[derive(Debug, Serialize)]
struct PostprocessStats {
    read_stats: BTreeMap<String, BTreeMap<String, u64>>,
    coverage: Vec<f64>,
    coverage_reads: u64,
}

fn open_text_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path).with_context(|| format!("Failed to open {}", path.display()))?;
    if path.extension().and_then(|s| s.to_str()) == Some("gz") {
        Ok(Box::new(BufReader::new(GzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

fn parse_gtf_attr(attributes: &str, key: &str) -> Option<String> {
    let quoted_prefix = format!("{key} \"");
    if let Some(pos) = attributes.find(&quoted_prefix) {
        let rest = &attributes[pos + quoted_prefix.len()..];
        if let Some(end) = rest.find('"') {
            return Some(rest[..end].to_string());
        }
    }
    if let Some(pos) = attributes.find(key) {
        let rest = attributes[pos + key.len()..].trim_start();
        if let Some(first) = rest.split(';').next() {
            let trimmed = first.trim().trim_matches('"');
            if !trimmed.is_empty() {
                return Some(trimmed.to_string());
            }
        }
    }
    None
}

fn merge_half_open_intervals(mut intervals: Vec<(i64, i64)>) -> Vec<(i64, i64)> {
    if intervals.is_empty() {
        return Vec::new();
    }
    intervals.sort_unstable();
    let mut merged = Vec::with_capacity(intervals.len());
    let (mut curr_start, mut curr_end) = intervals[0];
    for &(next_start, next_end) in &intervals[1..] {
        if next_start <= curr_end {
            if next_end > curr_end {
                curr_end = next_end;
            }
        } else {
            merged.push((curr_start, curr_end));
            curr_start = next_start;
            curr_end = next_end;
        }
    }
    merged.push((curr_start, curr_end));
    merged
}

fn build_exon_offsets(exons: &[(i64, i64)], strand: &str) -> Vec<(i64, i64, i64)> {
    let mut offsets = Vec::with_capacity(exons.len());
    let mut offset = 0i64;
    if strand == "-" {
        for &(exon_start, exon_end) in exons.iter().rev() {
            offsets.push((exon_start, exon_end, offset));
            offset += exon_end - exon_start;
        }
    } else {
        for &(exon_start, exon_end) in exons {
            offsets.push((exon_start, exon_end, offset));
            offset += exon_end - exon_start;
        }
    }
    offsets
}

fn build_bin_bounds(length: i64) -> [(i64, i64); 100] {
    let mut bounds = [(0i64, 0i64); 100];
    for (bin_idx, slot) in bounds.iter_mut().enumerate() {
        let b = bin_idx as i64;
        *slot = ((b * length) / 100, ((b + 1) * length) / 100);
    }
    bounds
}

fn load_gtf_data(
    gtf_path: &Path,
    collect_coverage: bool,
) -> Result<(FxHashMap<String, String>, GeneBodyModels)> {
    let mut gene_map: FxHashMap<String, String> = FxHashMap::default();
    #[derive(Default)]
    struct TxRaw {
        chrom: String,
        strand: String,
        exons: Vec<(i64, i64)>,
    }
    let mut transcripts: FxHashMap<String, FxHashMap<String, TxRaw>> = FxHashMap::default();

    let reader = open_text_reader(gtf_path)?;
    for line_res in reader.lines() {
        let line = line_res?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let mut parts = line.split('\t');
        let chrom = match parts.next() {
            Some(v) => v,
            None => continue,
        };
        let _source = parts.next();
        let feature_type = match parts.next() {
            Some(v) => v,
            None => continue,
        };
        if feature_type != "exon" {
            continue;
        }
        let start_str = match parts.next() {
            Some(v) => v,
            None => continue,
        };
        let end_str = match parts.next() {
            Some(v) => v,
            None => continue,
        };
        let _score = parts.next();
        let strand = match parts.next() {
            Some(v) => v,
            None => continue,
        };
        let _frame = parts.next();
        let attributes = match parts.next() {
            Some(v) => v,
            None => continue,
        };

        let gene_id = match parse_gtf_attr(attributes, "gene_id") {
            Some(v) if !v.is_empty() => v,
            _ => continue,
        };
        if !gene_map.contains_key(&gene_id) {
            let gene_name =
                parse_gtf_attr(attributes, "gene_name").unwrap_or_else(|| gene_id.clone());
            gene_map.insert(gene_id.clone(), gene_name);
        }

        if collect_coverage {
            let start: i64 = match start_str.parse() {
                Ok(v) => v,
                Err(_) => continue,
            };
            let end: i64 = match end_str.parse() {
                Ok(v) => v,
                Err(_) => continue,
            };
            let transcript_id =
                parse_gtf_attr(attributes, "transcript_id").unwrap_or_else(|| gene_id.clone());
            let tx = transcripts
                .entry(gene_id)
                .or_default()
                .entry(transcript_id)
                .or_default();
            if tx.chrom.is_empty() {
                tx.chrom = chrom.to_string();
                tx.strand = strand.to_string();
            }
            tx.exons.push((start, end + 1));
        }
    }

    let mut body_models = GeneBodyModels::default();
    if !collect_coverage {
        return Ok((gene_map, body_models));
    }

    struct BestTranscript {
        length: i64,
        transcript_id: String,
        chrom: String,
        strand: String,
        exons: Vec<(i64, i64)>,
    }

    for (gene_id, tx_by_id) in transcripts {
        let mut best: Option<BestTranscript> = None;
        for (transcript_id, tx) in tx_by_id {
            let exons = merge_half_open_intervals(tx.exons);
            let length: i64 = exons.iter().map(|(s, e)| e - s).sum();
            if length < 100 {
                continue;
            }
            let replace = match &best {
                None => true,
                Some(b) => (length, &transcript_id) > (b.length, &b.transcript_id),
            };
            if replace {
                best = Some(BestTranscript {
                    length,
                    transcript_id,
                    chrom: tx.chrom,
                    strand: tx.strand,
                    exons,
                });
            }
        }

        if let Some(BestTranscript {
            length,
            transcript_id: _,
            chrom,
            strand,
            exons,
        }) = best
        {
            let model_idx = body_models.models.len();
            for &(exon_start, exon_end) in &exons {
                let first_bin = exon_start.div_euclid(GENEBODY_BIN_SIZE);
                let last_bin = (exon_end - 1).div_euclid(GENEBODY_BIN_SIZE);
                for bin_id in first_bin..=last_bin {
                    body_models
                        .index
                        .entry((chrom.clone(), bin_id))
                        .or_default()
                        .push(model_idx);
                }
            }
            let exon_offsets = build_exon_offsets(&exons, &strand);
            let bin_bounds = build_bin_bounds(length);
            body_models.models.push(GeneModel {
                gene_id,
                strand,
                length,
                exon_offsets,
                bin_bounds,
            });
        }
    }

    Ok((gene_map, body_models))
}

fn load_saf_interval_index(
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

fn normalize_read_category(category: &str) -> &'static str {
    match category {
        "Exon" => "Exon",
        "Intron" => "Intron",
        "Intergenic" => "Intergenic",
        "Ambiguity" => "Ambiguity",
        "Unmapped" => "Unmapped",
        _ => "Other_Unassigned",
    }
}

fn is_pair_representative(record: &Record) -> bool {
    if record.is_secondary() || record.is_supplementary() {
        return false;
    }
    if !record.is_paired() {
        return true;
    }
    record.is_first_in_template()
}

fn fill_alignment_blocks_0based(record: &Record, blocks: &mut Vec<(i64, i64)>) {
    blocks.clear();
    let mut curr = record.pos();
    if curr < 0 {
        return;
    }
    for op in record.cigar().iter() {
        match *op {
            Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) => {
                let len = i64::from(len);
                if len > 0 {
                    blocks.push((curr, curr + len));
                    curr += len;
                }
            }
            Cigar::Del(len) | Cigar::RefSkip(len) => {
                curr += i64::from(len);
            }
            Cigar::Ins(_) | Cigar::SoftClip(_) | Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
}

type IntronChromBins = [FxHashMap<i64, Vec<IntronEntry>>; 3];

fn strand_slot(strand: &str) -> usize {
    match strand {
        "+" => 0,
        "-" => 1,
        _ => 2,
    }
}

fn candidate_intron_strand_slots(strand_mode: i32, is_reverse: bool) -> &'static [usize] {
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

fn best_intron_assignment_from_bins(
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
fn best_intron_assignment(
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

fn should_sample_for_coverage(qname: &[u8], cov_prefix: &[u8], sample_fraction: f64) -> bool {
    if sample_fraction >= 1.0 {
        return true;
    }
    if sample_fraction <= 0.0 {
        return false;
    }
    let mut hasher = Blake2b64::new();
    hasher.update(cov_prefix);
    hasher.update(qname);
    let digest = hasher.finalize();
    let mut bytes = [0u8; 8];
    bytes.copy_from_slice(&digest[..8]);
    let value = u64::from_be_bytes(bytes);
    const POW2_64: f64 = 18_446_744_073_709_551_616.0;
    ((value as f64) / POW2_64) < sample_fraction
}

fn project_blocks_to_gene_body(model: &GeneModel, blocks: &[(i64, i64)]) -> (i64, [f64; 100]) {
    let mut increments = [0.0f64; 100];
    let mut total_overlap = 0i64;
    let length = model.length;

    for &(block_start, block_end) in blocks {
        for &(exon_start, exon_end, exon_offset) in &model.exon_offsets {
            let ov_start = block_start.max(exon_start);
            let ov_end = block_end.min(exon_end);
            if ov_end <= ov_start {
                continue;
            }
            let (tx_start, tx_end) = if model.strand == "-" {
                (
                    exon_offset + (exon_end - ov_end),
                    exon_offset + (exon_end - ov_start),
                )
            } else {
                (
                    exon_offset + (ov_start - exon_start),
                    exon_offset + (ov_end - exon_start),
                )
            };
            total_overlap += ov_end - ov_start;
            if tx_end > tx_start {
                let first_bin = ((tx_start * 100) / length).min(99) as usize;
                let last_bin = (((tx_end - 1) * 100) / length).min(99) as usize;
                for (bin_idx, inc) in increments[first_bin..=last_bin].iter_mut().enumerate() {
                    let (bin_start, bin_end) = model.bin_bounds[first_bin + bin_idx];
                    if bin_end <= bin_start {
                        continue;
                    }
                    let overlap = tx_end.min(bin_end) - tx_start.max(bin_start);
                    if overlap > 0 {
                        *inc += (overlap as f64) / ((bin_end - bin_start) as f64);
                    }
                }
            }
        }
    }

    (total_overlap, increments)
}

fn update_coverage_from_bins(
    chrom_bins: &FxHashMap<i64, Vec<usize>>,
    blocks_1based: &[(i64, i64)],
    models: &[GeneModel],
    cov_arr: &mut [f64; 100],
) -> bool {
    if blocks_1based.is_empty() || models.is_empty() {
        return false;
    }
    let mut candidate_indices: FxHashSet<usize> = FxHashSet::default();
    for &(block_start, block_end) in blocks_1based {
        let first_bin = block_start.div_euclid(GENEBODY_BIN_SIZE);
        let last_bin = (block_end - 1).div_euclid(GENEBODY_BIN_SIZE);
        for bin_id in first_bin..=last_bin {
            if let Some(ids) = chrom_bins.get(&bin_id) {
                candidate_indices.extend(ids.iter().copied());
            }
        }
    }
    if candidate_indices.is_empty() {
        return false;
    }

    let mut ranked: Vec<(i64, &str, [f64; 100])> = Vec::new();
    for idx in candidate_indices {
        let model = &models[idx];
        let (overlap, increments) = project_blocks_to_gene_body(model, blocks_1based);
        if overlap > 0 {
            ranked.push((overlap, model.gene_id.as_str(), increments));
        }
    }
    if ranked.is_empty() {
        return false;
    }
    ranked.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(b.1)));
    if ranked.len() > 1 && ranked[0].0 == ranked[1].0 {
        return false;
    }

    for (dst, src) in cov_arr.iter_mut().zip(ranked[0].2.iter()) {
        *dst += *src;
    }
    true
}

fn set_string_tag(record: &mut Record, tag: &[u8; 2], value: &str) -> Result<()> {
    let _ = record.remove_aux(tag);
    record
        .push_aux(tag, Aux::String(value))
        .with_context(|| format!("Failed to set BAM tag {:?}", std::str::from_utf8(tag)))?;
    Ok(())
}

fn choose_assignment_from_xt(
    record: &Record,
) -> (Option<String>, Option<&'static str>, Option<&'static str>) {
    match record.aux(b"XT") {
        Err(_) => return (None, None, None),
        Ok(Aux::String(xt_val)) if !xt_val.is_empty() && !xt_val.contains("__INTRON__") => {
            return (Some(xt_val.to_string()), Some("E"), Some("Exon"));
        }
        _ => {}
    }

    let mut intron_gene: Option<String> = None;
    for (tag, aux) in record.aux_iter().flatten() {
        if tag != b"XT" {
            continue;
        }
        if let Aux::String(xt_val) = aux {
            if xt_val.is_empty() {
                continue;
            }
            if xt_val.contains("__INTRON__") {
                if intron_gene.is_none() {
                    if let Some(prefix) = xt_val.split("__INTRON__").next() {
                        intron_gene = Some(prefix.to_string());
                    }
                }
            } else {
                return (Some(xt_val.to_string()), Some("E"), Some("Exon"));
            }
        }
    }

    if let Some(gene) = intron_gene {
        return (Some(gene), Some("N"), Some("Intron"));
    }
    (None, None, None)
}

fn aux_str<'a>(record: &'a Record, tag: &[u8; 2]) -> Option<&'a str> {
    match record.aux(tag) {
        Ok(Aux::String(val)) => Some(val),
        _ => None,
    }
}

#[cfg(test)]
fn aux_string(record: &Record, tag: &[u8; 2]) -> Option<String> {
    aux_str(record, tag).map(str::to_string)
}

pub fn run(args: FcPostprocessArgs) -> Result<()> {
    let (gene_map, gene_models) = if let Some(ref gtf_path) = args.gtf {
        load_gtf_data(gtf_path, args.collect_coverage)?
    } else {
        (FxHashMap::default(), GeneBodyModels::default())
    };

    let intron_index = if let Some(ref saf_path) = args.intron_saf {
        load_saf_interval_index(saf_path)?
    } else {
        FxHashMap::default()
    };

    let mut reader = Reader::from_path(&args.input)
        .with_context(|| format!("Failed to open input BAM {}", args.input.display()))?;
    let io_threads = args.threads.max(1);
    let _ = reader.set_threads(io_threads);

    let header_view = reader.header().clone();
    let header = Header::from_template(&header_view);
    let target_names: Vec<String> = (0..header_view.target_count())
        .map(|tid| String::from_utf8_lossy(header_view.tid2name(tid)).into_owned())
        .collect();
    let tid_by_name: FxHashMap<&str, usize> = target_names
        .iter()
        .enumerate()
        .map(|(tid, name)| (name.as_str(), tid))
        .collect();

    let mut intron_by_tid: Vec<Option<IntronChromBins>> =
        (0..target_names.len()).map(|_| None).collect();
    for ((chrom, strand, bin_id), entries) in intron_index {
        if let Some(&tid) = tid_by_name.get(chrom.as_str()) {
            let slot = strand_slot(&strand);
            let bins = intron_by_tid[tid].get_or_insert_with(Default::default);
            bins[slot].insert(bin_id, entries);
        }
    }

    let mut cov_by_tid: Vec<Option<FxHashMap<i64, Vec<usize>>>> =
        (0..target_names.len()).map(|_| None).collect();
    for ((chrom, bin_id), ids) in gene_models.index {
        if let Some(&tid) = tid_by_name.get(chrom.as_str()) {
            let bins = cov_by_tid[tid].get_or_insert_with(FxHashMap::default);
            bins.insert(bin_id, ids);
        }
    }

    let mut writer = Writer::from_path(&args.output, &header, rust_htslib::bam::Format::Bam)
        .with_context(|| format!("Failed to open output BAM {}", args.output.display()))?;
    let _ = writer.set_threads(io_threads);
    let _ = writer.set_compression_level(CompressionLevel::Level(1));

    let cov_prefix = format!("{}|{}|", args.coverage_sample_seed, args.source_label);
    let mut read_stats_fast: FxHashMap<String, FxHashMap<&'static str, u64>> = FxHashMap::default();
    let mut cov_arr = [0.0f64; 100];
    let mut cov_count: u64 = 0;
    let mut blocks_buf: Vec<(i64, i64)> = Vec::with_capacity(16);

    let mut record = Record::new();
    while let Some(res) = reader.read(&mut record) {
        res.context("Error reading BAM record")?;

        blocks_buf.clear();
        let mut blocks_parsed = false;

        let (gene_id, re_tag, assigned_category) = choose_assignment_from_xt(&record);
        let mut final_gene_id = gene_id
            .clone()
            .or_else(|| aux_str(&record, b"GX").map(str::to_string));
        let category: &'static str;

        if let (Some(gid), Some(re), Some(cat)) = (gene_id, re_tag, assigned_category) {
            set_string_tag(&mut record, b"GX", &gid)?;
            set_string_tag(&mut record, b"RE", re)?;
            category = cat;
        } else {
            let xs_val = aux_str(&record, b"XS");
            let status_suffix = xs_val.and_then(|v| v.strip_prefix("Unassigned_"));

            if matches!(status_suffix, Some("NoFeatures") | Some("Ambiguity")) {
                let (intron_gene, intron_cat) = if !record.is_unmapped() {
                    let tid = record.tid();
                    if tid >= 0 {
                        if let Some(Some(chrom_bins)) = intron_by_tid.get(tid as usize) {
                            fill_alignment_blocks_0based(&record, &mut blocks_buf);
                            blocks_parsed = true;
                            best_intron_assignment_from_bins(
                                chrom_bins,
                                &blocks_buf,
                                args.strand_mode,
                                record.is_reverse(),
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
                    set_string_tag(&mut record, b"GX", &igene)?;
                    set_string_tag(&mut record, b"RE", "N")?;
                    final_gene_id = Some(igene);
                    category = "Intron";
                } else if intron_cat == "Ambiguity" || status_suffix == Some("Ambiguity") {
                    category = "Ambiguity";
                } else {
                    set_string_tag(&mut record, b"RE", "I")?;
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
            set_string_tag(&mut record, b"SR", &args.source_label)?;
        }

        if let Some(ref fgid) = final_gene_id {
            if !gene_map.is_empty() {
                let gname = gene_map.get(fgid).map(String::as_str).unwrap_or(fgid);
                set_string_tag(&mut record, b"GN", gname)?;
            }
        }

        if is_pair_representative(&record) {
            let cb_opt = aux_str(&record, b"CB").filter(|s| !s.is_empty());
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
                && !gene_models.models.is_empty()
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
                            fill_alignment_blocks_0based(&record, &mut blocks_buf);
                        }
                        for b in &mut blocks_buf {
                            b.0 += 1;
                            b.1 += 1;
                        }
                        if update_coverage_from_bins(
                            chrom_bins,
                            &blocks_buf,
                            &gene_models.models,
                            &mut cov_arr,
                        ) {
                            cov_count += 1;
                        }
                    }
                }
            }
        }

        writer
            .write(&record)
            .context("Failed to write processed BAM record")?;
    }

    drop(writer);

    let read_stats: BTreeMap<String, BTreeMap<String, u64>> = read_stats_fast
        .into_iter()
        .map(|(cb, m)| {
            let inner = m.into_iter().map(|(k, v)| (k.to_string(), v)).collect();
            (cb, inner)
        })
        .collect();

    if let Some(parent) = args.stats_out.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    let tmp_stats = args
        .stats_out
        .with_extension(format!("{}.tmp.json", std::process::id()));
    let payload = PostprocessStats {
        read_stats,
        coverage: cov_arr.to_vec(),
        coverage_reads: cov_count,
    };
    {
        let file = File::create(&tmp_stats)?;
        let mut bw = BufWriter::new(file);
        serde_json::to_writer(&mut bw, &payload)?;
        bw.flush()?;
    }
    fs::rename(&tmp_stats, &args.stats_out)?;

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::header::HeaderRecord;
    use rust_htslib::bam::record::CigarString;

    fn temp_dir(name: &str) -> PathBuf {
        let dir =
            std::env::temp_dir().join(format!("mfs_accel_test_{}_{}", name, std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn test_gene_body_projection_strand_orientation() {
        let dir = temp_dir("cov_strand");
        let gtf = dir.join("genes.gtf");
        fs::write(
            &gtf,
            "chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id \"plus\"; transcript_id \"plus_t1\"; gene_name \"plus\";\n\
             chr1\tT\texon\t1\t100\t.\t-\t.\tgene_id \"minus\"; transcript_id \"minus_t1\"; gene_name \"minus\";\n",
        )
        .unwrap();

        let (gene_map, models) = load_gtf_data(&gtf, true).unwrap();
        assert_eq!(gene_map.get("plus").map(String::as_str), Some("plus"));

        let plus = models.models.iter().find(|m| m.gene_id == "plus").unwrap();
        let minus = models.models.iter().find(|m| m.gene_id == "minus").unwrap();

        let (ov_p, bins_p) = project_blocks_to_gene_body(plus, &[(1, 11)]);
        let (ov_m, bins_m) = project_blocks_to_gene_body(minus, &[(91, 101)]);
        assert_eq!(ov_p, 10);
        assert_eq!(ov_m, 10);
        assert!(bins_p[..10].iter().all(|&v| (v - 1.0).abs() < 1e-9));
        assert!(bins_m[..10].iter().all(|&v| (v - 1.0).abs() < 1e-9));
        assert!((bins_p[10] - 0.0).abs() < 1e-9);
        assert!((bins_m[10] - 0.0).abs() < 1e-9);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_intron_assignment_and_ambiguity() {
        let dir = temp_dir("intron_saf");
        let saf = dir.join("introns.saf");
        fs::write(
            &saf,
            "GeneID\tChr\tStart\tEnd\tStrand\n\
             geneA__INTRON__\tchr1\t121\t149\t+\n\
             geneA__INTRON__\tchr1\t121\t149\t+\n\
             geneB__INTRON__\tchr1\t200\t230\t-\n",
        )
        .unwrap();

        let index = load_saf_interval_index(&saf).unwrap();
        assert_eq!(
            best_intron_assignment("chr1", &[(124, 130)], 0, false, &index),
            (Some("geneA".to_string()), "Intron")
        );
        assert_eq!(
            best_intron_assignment("chr1", &[(124, 130)], 1, true, &index),
            (None, "Intergenic")
        );
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_fc_postprocess_bam_end_to_end() {
        let dir = temp_dir("e2e");
        let gtf = dir.join("genes.gtf");
        let saf = dir.join("introns.saf");
        let in_bam = dir.join("in.bam");
        let out_bam = dir.join("out.bam");
        let stats_out = dir.join("stats.json");

        fs::write(
            &gtf,
            "chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GeneOne\";\n",
        )
        .unwrap();
        fs::write(
            &saf,
            "GeneID\tChr\tStart\tEnd\tStrand\n\
             G1__INTRON__\tchr1\t150\t250\t+\n",
        )
        .unwrap();

        let mut header = Header::new();
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "chr1")
                .push_tag(b"LN", 1000),
        );
        {
            let mut writer =
                Writer::from_path(&in_bam, &header, rust_htslib::bam::Format::Bam).unwrap();

            // 1. Exon read with CB
            let mut r1 = Record::new();
            r1.set(
                b"q1",
                Some(&CigarString(vec![Cigar::Match(20)])),
                b"ACGTACGTACGTACGTACGT",
                &[30; 20],
            );
            r1.set_tid(0);
            r1.set_pos(0);
            r1.set_flags(99);
            r1.push_aux(b"XT", Aux::String("G1")).unwrap();
            r1.push_aux(b"CB", Aux::String("A1")).unwrap();
            writer.write(&r1).unwrap();

            // 2. Intron read (Unassigned_NoFeatures) with CB
            let mut r2 = Record::new();
            r2.set(
                b"q2",
                Some(&CigarString(vec![Cigar::Match(20)])),
                b"ACGTACGTACGTACGTACGT",
                &[30; 20],
            );
            r2.set_tid(0);
            r2.set_pos(160);
            r2.set_flags(99);
            r2.push_aux(b"XS", Aux::String("Unassigned_NoFeatures"))
                .unwrap();
            r2.push_aux(b"CB", Aux::String("A1")).unwrap();
            writer.write(&r2).unwrap();

            // 3. Unused BC read (no CB)
            let mut r3 = Record::new();
            r3.set(
                b"q3",
                Some(&CigarString(vec![Cigar::Match(20)])),
                b"ACGTACGTACGTACGTACGT",
                &[30; 20],
            );
            r3.set_tid(0);
            r3.set_pos(0);
            r3.set_flags(99);
            r3.push_aux(b"XT", Aux::String("G1")).unwrap();
            writer.write(&r3).unwrap();
        }

        run(FcPostprocessArgs {
            input: in_bam,
            output: out_bam.clone(),
            stats_out: stats_out.clone(),
            source_label: "UMI".to_string(),
            strand_mode: 1,
            intron_saf: Some(saf),
            gtf: Some(gtf),
            collect_coverage: true,
            coverage_sample_fraction: 1.0,
            coverage_sample_seed: 42,
            threads: 2,
        })
        .unwrap();

        let stats_text = fs::read_to_string(&stats_out).unwrap();
        let parsed: serde_json::Value = serde_json::from_str(&stats_text).unwrap();
        assert_eq!(parsed["read_stats"]["A1"]["Exon"], 1);
        assert_eq!(parsed["read_stats"]["A1"]["Intron"], 1);
        assert_eq!(parsed["read_stats"]["A1"]["UMI_Reads"], 2);
        assert_eq!(parsed["read_stats"]["__NO_CB__"]["Unused BC"], 1);

        let mut reader = Reader::from_path(&out_bam).unwrap();
        let mut recs = Vec::new();
        for r in reader.records() {
            recs.push(r.unwrap());
        }
        assert_eq!(recs.len(), 3);
        assert_eq!(aux_string(&recs[0], b"GX").as_deref(), Some("G1"));
        assert_eq!(aux_string(&recs[0], b"RE").as_deref(), Some("E"));
        assert_eq!(aux_string(&recs[0], b"GN").as_deref(), Some("GeneOne"));
        assert_eq!(aux_string(&recs[0], b"SR").as_deref(), Some("UMI"));
        assert_eq!(aux_string(&recs[1], b"GX").as_deref(), Some("G1"));
        assert_eq!(aux_string(&recs[1], b"RE").as_deref(), Some("N"));

        let _ = fs::remove_dir_all(&dir);
    }

    fn append_raw_xt_tag(record: &mut Record, val: &str) {
        let mut nul_val = val.as_bytes().to_vec();
        nul_val.push(0);
        let rc = unsafe {
            rust_htslib::htslib::bam_aux_append(
                record.inner_mut(),
                c"XT".as_ptr(),
                b'Z' as std::os::raw::c_char,
                nul_val.len() as std::os::raw::c_int,
                nul_val.as_ptr(),
            )
        };
        assert_eq!(rc, 0);
    }

    #[test]
    fn test_choose_assignment_from_xt_prefers_exon_across_multiple_tags() {
        // Case 1: Intron XT precedes Exon XT -> must choose Exon (G2)
        let mut r1 = Record::new();
        r1.set(
            b"q_multi_1",
            Some(&CigarString(vec![Cigar::Match(10)])),
            b"ACGTACGTAC",
            &[30; 10],
        );
        append_raw_xt_tag(&mut r1, "G1__INTRON__");
        append_raw_xt_tag(&mut r1, "G2");
        assert_eq!(
            choose_assignment_from_xt(&r1),
            (Some("G2".to_string()), Some("E"), Some("Exon"))
        );

        // Case 2: Empty XT precedes Exon XT -> must choose Exon (G2)
        let mut r2 = Record::new();
        r2.set(
            b"q_multi_2",
            Some(&CigarString(vec![Cigar::Match(10)])),
            b"ACGTACGTAC",
            &[30; 10],
        );
        append_raw_xt_tag(&mut r2, "");
        append_raw_xt_tag(&mut r2, "G2");
        assert_eq!(
            choose_assignment_from_xt(&r2),
            (Some("G2".to_string()), Some("E"), Some("Exon"))
        );

        // Case 3: Only Intron XT -> must choose Intron (G1)
        let mut r3 = Record::new();
        r3.set(
            b"q_multi_3",
            Some(&CigarString(vec![Cigar::Match(10)])),
            b"ACGTACGTAC",
            &[30; 10],
        );
        append_raw_xt_tag(&mut r3, "G1__INTRON__");
        assert_eq!(
            choose_assignment_from_xt(&r3),
            (Some("G1".to_string()), Some("N"), Some("Intron"))
        );
    }
}
