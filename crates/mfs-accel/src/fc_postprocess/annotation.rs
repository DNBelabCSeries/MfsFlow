use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use rustc_hash::FxHashMap;

pub(super) const GENEBODY_BIN_SIZE: i64 = 100_000;

#[derive(Debug, Clone)]
pub(crate) struct GeneModel {
    pub(crate) gene_id: String,
    pub(super) strand: String,
    pub(super) length: i64,
    pub(super) exon_offsets: Vec<(i64, i64, i64)>,
    pub(super) bin_bounds: [(i64, i64); 100],
}

#[derive(Debug, Default)]
pub(crate) struct GeneBodyModels {
    pub(crate) models: Vec<GeneModel>,
    pub(crate) index: FxHashMap<(String, i64), Vec<usize>>,
}

pub(crate) fn open_text_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path).with_context(|| format!("Failed to open {}", path.display()))?;
    if path
        .extension()
        .and_then(|s| s.to_str())
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
    {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

fn parse_gtf_attr(attributes: &str, key: &str) -> Option<String> {
    const SEPARATORS: [char; 7] = [' ', '\t', '\r', '\n', '\u{b}', '\u{c}', '='];
    let mut in_quotes = false;
    let mut escaped = false;
    let fields = attributes.split(|c| {
        if escaped {
            escaped = false;
        } else if in_quotes && c == '\\' {
            escaped = true;
        } else if c == '"' {
            in_quotes = !in_quotes;
        } else if c == ';' && !in_quotes {
            return true;
        }
        false
    });
    for field in fields {
        let trimmed = field.trim();
        let Some(rest) = trimmed.strip_prefix(key) else {
            continue;
        };
        if !rest.starts_with(SEPARATORS) {
            continue;
        }
        let value = rest.trim_start_matches(SEPARATORS);
        if let Some(quoted) = value.strip_prefix('"') {
            if let Some(inner) = quoted.strip_suffix('"').filter(|s| !s.is_empty()) {
                // An escaped quote belongs to the value, even when followed by a semicolon.
                let mut escaped = false;
                let valid = inner.chars().all(|c| {
                    if escaped {
                        escaped = false;
                    } else if c == '\\' {
                        escaped = true;
                    } else if c == '"' {
                        return false;
                    }
                    true
                });
                if valid && !escaped {
                    return Some(inner.to_string());
                }
            }
        } else if !value.is_empty() {
            return Some(value.to_string());
        }
    }
    None
}

pub(crate) fn merge_half_open_intervals(mut intervals: Vec<(i64, i64)>) -> Vec<(i64, i64)> {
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

pub(super) fn build_exon_offsets(exons: &[(i64, i64)], strand: &str) -> Vec<(i64, i64, i64)> {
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

pub(super) fn build_bin_bounds(length: i64) -> [(i64, i64); 100] {
    let mut bounds = [(0i64, 0i64); 100];
    for (bin_idx, slot) in bounds.iter_mut().enumerate() {
        let b = bin_idx as i64;
        *slot = ((b * length) / 100, ((b + 1) * length) / 100);
    }
    bounds
}

pub(crate) fn load_gtf_data(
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
