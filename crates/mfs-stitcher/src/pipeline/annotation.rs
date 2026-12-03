use std::time::Instant;

use super::PipelineConfig;
use crate::isoform::{
    build_isoform_indices_from_gtf, dump_isoform_json, load_isoform_json_with_kind, GeneIsoformMap,
    IndexKind,
};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{Context, Result};
use rust_htslib::bam;

use super::GeneInfo;

/// Load cell whitelist
pub(super) fn load_cell_set<P: AsRef<Path>>(path: P) -> Result<HashSet<String>> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    let mut set = HashSet::new();
    for line in reader.lines() {
        let l = line?.trim().to_string();
        if !l.is_empty() {
            set.insert(l);
        }
    }
    Ok(set)
}

/// Load gene whitelist
pub(super) fn load_gene_set<P: AsRef<Path>>(path: P) -> Result<HashSet<String>> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    let mut set = HashSet::new();
    for line in reader.lines() {
        let l = line?.trim().to_string();
        if !l.is_empty() {
            set.insert(l);
        }
    }
    Ok(set)
}

/// Extract attribute value by key from GTF line
fn extract_gtf_attr<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    for part in attrs.split(';') {
        let part = part.trim();
        if let Some(rem) = part.strip_prefix(key) {
            if rem.starts_with(' ') || rem.starts_with('\t') || rem.starts_with('=') {
                let val = rem.trim().trim_matches('"');
                return Some(val);
            }
        }
    }
    None
}

/// Parse genes from GTF file
pub fn load_genes_from_gtf(
    gtf_path: &Path,
    header: &bam::HeaderView,
    contig_filter: Option<&str>,
    gene_set: Option<&HashSet<String>>,
    gene_identifier: &str,
) -> Result<Vec<GeneInfo>> {
    let file = File::open(gtf_path).with_context(|| format!("Opening GTF: {:?}", gtf_path))?;
    let reader = BufReader::new(file);

    let mut genes_map: HashMap<String, GeneInfo> = HashMap::new();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 9 {
            continue;
        }
        let feature = fields[2];
        if feature != "gene" {
            continue;
        }
        let seqid = fields[0];
        if let Some(c) = contig_filter {
            if seqid != c {
                continue;
            }
        }

        // Check if contig exists in BAM header
        let tid = match header.tid(seqid.as_bytes()) {
            Some(t) => t,
            None => continue,
        };

        let start: i64 = match fields[3].parse() {
            Ok(s) => s,
            Err(_) => continue,
        };
        let end: i64 = match fields[4].parse() {
            Ok(e) => e,
            Err(_) => continue,
        };

        let gene_id = match extract_gtf_attr(fields[8], gene_identifier) {
            Some(id) => id.to_string(),
            None => {
                // Fallback to gene_id
                match extract_gtf_attr(fields[8], "gene_id") {
                    Some(id) => id.to_string(),
                    None => continue,
                }
            }
        };

        if let Some(set) = gene_set {
            if !set.contains(&gene_id) {
                continue;
            }
        }

        genes_map.entry(gene_id.clone()).or_insert(GeneInfo {
            gene_id,
            seqid: seqid.to_string(),
            start,
            end,
            tid,
        });
    }

    let mut genes: Vec<GeneInfo> = genes_map.into_values().collect();
    genes.sort_by(|a, b| {
        (a.tid, a.start, a.end, a.gene_id.as_str()).cmp(&(
            b.tid,
            b.start,
            b.end,
            b.gene_id.as_str(),
        ))
    });
    Ok(genes)
}

pub(super) fn load_isoform_indices(
    config: &PipelineConfig,
    gene_set: Option<&HashSet<String>>,
) -> Result<(Option<GeneIsoformMap>, Option<GeneIsoformMap>)> {
    let (isoform_map, refskip_map) = if !config.skip_iso {
        if config.isoform_file.is_some() && config.junction_file.is_some() {
            println!("Loading isoform dictionary from JSON...");
            let iso = load_isoform_json_with_kind(
                config.isoform_file.as_ref().unwrap(),
                IndexKind::Exon,
            )?;
            println!("Loading junction dictionary from JSON...");
            let jun = load_isoform_json_with_kind(
                config.junction_file.as_ref().unwrap(),
                IndexKind::RefSkip,
            )?;
            (Some(iso), Some(jun))
        } else {
            println!("Building in-memory isoform and junction index directly from GTF (Zero-friction on-the-fly mode)...");
            let index_start = Instant::now();
            let (iso, jun) = build_isoform_indices_from_gtf(
                &config.gtf_file,
                config.contig.as_deref(),
                gene_set,
                &config.gene_identifier,
            )?;
            println!(
                "Indexed {} genes for isoform calling in {:.2}s.",
                iso.len(),
                index_start.elapsed().as_secs_f64()
            );

            if let Some(ref prefix) = config.dump_index {
                let iso_path = format!("{}.intervals.json.gz", prefix.display());
                let jun_path = format!("{}.refskip.json.gz", prefix.display());
                println!(
                    "Saving generated indices to {:?} and {:?}",
                    iso_path, jun_path
                );
                dump_isoform_json(&iso, &iso_path)?;
                dump_isoform_json(&jun, &jun_path)?;
            }

            (Some(iso), Some(jun))
        }
    } else {
        println!("Skipping isoform calling (--skip-iso).");
        (None, None)
    };

    Ok((isoform_map, refskip_map))
}
