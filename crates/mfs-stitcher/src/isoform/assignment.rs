use std::collections::HashSet;

use super::GeneIsoformMap;

use crate::interval::IntervalSet;

/// Find compatible transcripts for a stitched molecule.
pub fn find_compatible_transcripts(
    gene_id: &str,
    ref_intervals: &IntervalSet,
    skipped_intervals: &IntervalSet,
    isoform_map: Option<&GeneIsoformMap>,
    refskip_map: Option<&GeneIsoformMap>,
) -> Option<String> {
    let mut tx_candidates: Option<HashSet<String>> = None;

    if let Some(iso_map) = isoform_map {
        if let Some(entries) = iso_map.get(gene_id) {
            let mut matching_sets: Vec<&HashSet<String>> = Vec::new();
            for entry in entries {
                let inter = entry.intervals.intersection(ref_intervals);
                if inter.total_len() > 4 {
                    matching_sets.push(&entry.transcripts);
                }
            }

            if !matching_sets.is_empty() {
                let mut current: HashSet<String> = matching_sets[0].clone();
                for next_set in &matching_sets[1..] {
                    current.retain(|x| next_set.contains(x));
                }
                tx_candidates = Some(current);
            }
        }
    }

    if let Some(rs_map) = refskip_map {
        if let Some(entries) = rs_map.get(gene_id) {
            let mut matching_sets: Vec<&HashSet<String>> = Vec::new();
            for entry in entries {
                let inter = entry.intervals.intersection(skipped_intervals);
                if inter.total_len() > 4 {
                    matching_sets.push(&entry.transcripts);
                }
            }

            if !matching_sets.is_empty() {
                let mut current: HashSet<String> = matching_sets[0].clone();
                for next_set in &matching_sets[1..] {
                    current.retain(|x| next_set.contains(x));
                }

                if let Some(ref mut existing) = tx_candidates {
                    existing.retain(|x| current.contains(x));
                } else {
                    tx_candidates = Some(current);
                }
            }
        }
    }

    let candidates = tx_candidates?;
    if candidates.is_empty() {
        return None;
    }

    let mut sorted: Vec<String> = candidates.into_iter().collect();
    sorted.sort();
    Some(sorted.join(","))
}
