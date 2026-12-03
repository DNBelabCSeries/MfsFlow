use anyhow::{Context, Result};
use rayon::prelude::*;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use crate::interval::{Interval, IntervalSet};

use super::{AnnotatedIntervalEntry, GeneIsoformMap};

/// Sweep-line interval discretization algorithm (matching gtf_to_json.py linear time logic)
pub fn create_interval_entries_sweep_line(
    isoform_dict: &HashMap<String, IntervalSet>,
) -> Vec<AnnotatedIntervalEntry> {
    #[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
    struct Event<'a> {
        pos: i64,
        delta: i32, // +1 for start, -1 for end + 1
        transcript: &'a str,
    }

    let mut events = Vec::new();
    for (transcript, iv_set) in isoform_dict {
        for iv in &iv_set.intervals {
            events.push(Event {
                pos: iv.start,
                delta: 1,
                transcript: transcript.as_str(),
            });
            events.push(Event {
                pos: iv.end + 1,
                delta: -1,
                transcript: transcript.as_str(),
            });
        }
    }

    if events.is_empty() {
        return Vec::new();
    }

    // Sort by pos
    events.sort_by_key(|e| e.pos);

    let mut active: BTreeSet<&str> = BTreeSet::new();
    let mut last_pos = events[0].pos;
    let mut segs_by_set: HashMap<Vec<String>, Vec<Interval>> = HashMap::new();

    let n_events = events.len();
    let mut i = 0;
    while i < n_events {
        let pos = events[i].pos;
        if pos > last_pos && !active.is_empty() {
            let key: Vec<String> = active.iter().map(|s| s.to_string()).collect();
            segs_by_set
                .entry(key)
                .or_default()
                .push(Interval::new(last_pos, pos - 1));
        }

        while i < n_events && events[i].pos == pos {
            if events[i].delta > 0 {
                active.insert(events[i].transcript);
            } else {
                active.remove(events[i].transcript);
            }
            i += 1;
        }
        last_pos = pos;
    }

    let mut entries = Vec::with_capacity(segs_by_set.len());
    for (tr_list, segs) in segs_by_set {
        let merged_set = IntervalSet::from_intervals(segs);
        let transcripts: HashSet<String> = tr_list.into_iter().collect();
        entries.push(AnnotatedIntervalEntry {
            intervals: merged_set,
            transcripts,
        });
    }

    entries
}

/// Helper to extract attribute value from GTF line (strictly matching key followed by delimiter)
pub fn extract_attr<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    for part in attrs.split(';') {
        let part = part.trim();
        if let Some(rest) = part.strip_prefix(key) {
            if rest.starts_with(|c: char| c.is_whitespace() || c == '=') {
                let val = rest.trim_start_matches(|c: char| c.is_whitespace() || c == '=');
                let val = val.trim().trim_matches('"');
                if !val.is_empty() {
                    return Some(val);
                }
            }
        }
    }
    None
}

/// Build both isoform exonic intervals and refskip junction indices directly from a GTF file in memory.
/// Converts GTF 1-based coordinates to 0-based coordinates to match BAM reference coordinates.
pub fn build_isoform_indices_from_gtf(
    gtf_path: &Path,
    contig_filter: Option<&str>,
    gene_set: Option<&HashSet<String>>,
    gene_identifier: &str,
) -> Result<(GeneIsoformMap, GeneIsoformMap)> {
    let file = File::open(gtf_path).with_context(|| format!("Opening GTF: {:?}", gtf_path))?;
    let reader = BufReader::new(file);

    // Group exons by gene_id -> transcript_id -> list of (start, end)
    let mut gene_tx_exons: HashMap<String, HashMap<String, Vec<Interval>>> = HashMap::new();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 9 {
            continue;
        }
        if fields[2] != "exon" {
            continue;
        }

        let seqid = fields[0];
        if let Some(c) = contig_filter {
            if seqid != c {
                continue;
            }
        }

        let start_1based: i64 = match fields[3].parse() {
            Ok(s) => s,
            Err(_) => continue,
        };
        let end_1based: i64 = match fields[4].parse() {
            Ok(e) => e,
            Err(_) => continue,
        };
        if start_1based > end_1based {
            continue;
        }

        // Convert GTF 1-based inclusive coordinates to BAM 0-based inclusive coordinates
        let start_0based = (start_1based - 1).max(0);
        let end_0based = (end_1based - 1).max(0);

        let attrs = fields[8];
        let gene_id = match extract_attr(attrs, gene_identifier) {
            Some(g) => g.to_string(),
            None => match extract_attr(attrs, "gene_id") {
                Some(g) => g.to_string(),
                None => continue,
            },
        };

        if let Some(set) = gene_set {
            if !set.contains(&gene_id) {
                continue;
            }
        }

        let transcript_id = match extract_attr(attrs, "transcript_id") {
            Some(t) => t.to_string(),
            None => continue,
        };

        gene_tx_exons
            .entry(gene_id)
            .or_default()
            .entry(transcript_id)
            .or_default()
            .push(Interval::new(start_0based, end_0based));
    }

    // Parallel process each gene using Rayon
    let genes: Vec<(String, HashMap<String, Vec<Interval>>)> = gene_tx_exons.into_iter().collect();

    let computed: Vec<(
        String,
        Vec<AnnotatedIntervalEntry>,
        Vec<AnnotatedIntervalEntry>,
    )> = genes
        .into_par_iter()
        .map(|(gene_id, tx_exons)| {
            let mut isoform_dict: HashMap<String, IntervalSet> =
                HashMap::with_capacity(tx_exons.len());
            let mut refskip_dict: HashMap<String, IntervalSet> =
                HashMap::with_capacity(tx_exons.len());

            for (tx_id, mut exons) in tx_exons {
                exons.sort_by_key(|e| e.start);
                let exon_set = IntervalSet::from_intervals(exons.clone());
                isoform_dict.insert(tx_id.clone(), exon_set);

                let mut introns = Vec::new();
                if exons.len() > 1 {
                    for i in 0..exons.len() - 1 {
                        let int_start = exons[i].end + 1;
                        let int_end = exons[i + 1].start - 1;
                        if int_start <= int_end {
                            introns.push(Interval::new(int_start, int_end));
                        }
                    }
                }
                let refskip_set = IntervalSet::from_intervals(introns);
                refskip_dict.insert(tx_id, refskip_set);
            }

            let iso_entries = create_interval_entries_sweep_line(&isoform_dict);
            let refskip_entries = create_interval_entries_sweep_line(&refskip_dict);

            (gene_id, iso_entries, refskip_entries)
        })
        .collect();

    let mut isoform_map: GeneIsoformMap = HashMap::with_capacity(computed.len());
    let mut refskip_map: GeneIsoformMap = HashMap::with_capacity(computed.len());

    for (gene_id, iso_entries, refskip_entries) in computed {
        if !iso_entries.is_empty() {
            isoform_map.insert(gene_id.clone(), iso_entries);
        }
        if !refskip_entries.is_empty() {
            refskip_map.insert(gene_id, refskip_entries);
        }
    }

    Ok((isoform_map, refskip_map))
}
