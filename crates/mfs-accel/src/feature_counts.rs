// SPDX-License-Identifier: GPL-3.0-or-later
// Derived from Subread readSummary.c by Yang Liao and Wei Shi.
// Source: https://github.com/ShiLab-Bioinformatics/subread/blob/735adcdc4813e88184028e202057fe5516a3ac12/src/readSummary.c
// See crates/mfs-accel/COPYING for the license.

use std::borrow::Cow;

use rust_htslib::bam::{record::Cigar, Record};
use rustc_hash::FxHashMap;

use crate::fc_postprocess::{effective_intron_is_reverse, IntronChromBins};

pub(crate) const BIN_SIZE: i64 = 100_000;
type Intervals = Vec<(i64, i64)>;

#[derive(Debug, PartialEq, Eq)]
pub(crate) enum ExonCall<'a> {
    Assigned(Cow<'a, str>),
    NoFeatures,
    Ambiguity,
    OverlappingLength,
}

// calc_score_overlaps merges intersections for a meta-feature across both
// mates and across annotation rows before measuring covered bases.
pub(crate) fn union_length(intervals: &mut [(i64, i64)]) -> i64 {
    intervals.sort_unstable();
    let mut covered = 0;
    let mut right = i64::MIN;
    for &(start, end) in intervals.iter() {
        covered += (end - start.max(right)).max(0);
        right = right.max(end);
    }
    covered
}

pub(crate) fn chimeric_pair(records: &[Record]) -> bool {
    if let [first, second] = records {
        !first.is_unmapped()
            && !second.is_unmapped()
            && (first.tid() != second.tid() || first.is_reverse() == second.is_reverse())
    } else {
        false
    }
}

// calc_total_frag_len uses the union of reference sections. parse_bin extends
// those sections by soft clips for the denominator only, and retains inserted
// bases separately because they do not overlap any reference feature.
fn fragment_length(records: &[Record], blocks: &[Intervals]) -> i64 {
    let mut sections = Vec::new();
    let mut ends = Vec::with_capacity(records.len());
    for (record, alignment) in records.iter().zip(blocks) {
        let offset = sections.len();
        sections.extend_from_slice(alignment);
        let mut read_insertions = Vec::new();
        if sections.len() != offset {
            let cigar = record.cigar();
            let mut cursor = record.pos();
            for op in cigar.iter() {
                match *op {
                    Cigar::Match(n)
                    | Cigar::Equal(n)
                    | Cigar::Diff(n)
                    | Cigar::Del(n)
                    | Cigar::RefSkip(n) => cursor += i64::from(n),
                    Cigar::Ins(n) => read_insertions.push((cursor, i64::from(n))),
                    _ => {}
                }
            }
            let mut visible = cigar
                .iter()
                .filter(|op| !matches!(op, Cigar::HardClip(_) | Cigar::Pad(_)));
            if let Some(Cigar::SoftClip(n)) = visible.next() {
                sections[offset].0 = (sections[offset].0 - i64::from(*n)).max(-1);
            }
            if let Some(Cigar::SoftClip(n)) = visible.next_back() {
                sections.last_mut().unwrap().1 += i64::from(*n);
            }
        }
        ends.push((offset..sections.len(), read_insertions));
    }

    // In the shared reference span, calc_total_frag_len retains insertions
    // supported by both mates at the same position and with the same length.
    let mut inserted_bases = 0;
    for (end, (_, insertions)) in ends.iter().enumerate() {
        let other = ends.get(1 - end);
        for &(position, length) in insertions {
            let covered_by_mate = other.is_some_and(|(span, _)| {
                sections[span.clone()]
                    .iter()
                    .any(|&(start, stop)| start <= position && position < stop)
            });
            if !covered_by_mate
                || (end == 0 && other.is_some_and(|(_, mate)| mate.contains(&(position, length))))
            {
                inserted_bases += length;
            }
        }
    }
    union_length(&mut sections) + inserted_bases
}

#[derive(Default)]
struct GeneHit {
    intersections: Intervals,
    ends: u8,
}

// The bin index is MfsFlow's. Scoring and winner selection below follow
// Subread's calc_score_overlaps and vote_and_add_count for --largestOverlap.
pub(crate) fn assign_exons<'a>(
    records: &[Record],
    blocks: &[Intervals],
    annotation: &'a [Option<IntronChromBins>],
    strand_mode: i32,
    fraction_overlap: f64,
    allow_multi_overlap: bool,
) -> ExonCall<'a> {
    let mut hits: FxHashMap<&str, GeneHit> = FxHashMap::default();
    for (end, (record, sections)) in records.iter().zip(blocks).enumerate() {
        let Some(Some(bins)) = annotation.get(record.tid() as usize) else {
            continue;
        };
        // In SAF, featureCounts v2.1.1 handles "." like negative for strand checks.
        let reverse = effective_intron_is_reverse(record);
        for (slot, entries) in bins.iter().enumerate() {
            if strand_mode != 0 && ((slot != 0) != (reverse ^ (strand_mode == 2))) {
                continue;
            }
            for &(start, stop) in sections {
                for bin in start.div_euclid(BIN_SIZE)..=(stop - 1).div_euclid(BIN_SIZE) {
                    for feature in entries.get(&bin).into_iter().flatten() {
                        let left = start.max(feature.start);
                        let right = stop.min(feature.end);
                        if left < right {
                            let hit = hits.entry(feature.gene_id.as_str()).or_default();
                            hit.intersections.push((left, right));
                            hit.ends |= if end == 0 { 1 } else { 2 };
                        }
                    }
                }
            }
        }
    }
    if hits.is_empty() {
        return ExonCall::NoFeatures;
    }

    let fraction_bases = if fraction_overlap > 0.0 {
        fraction_overlap * fragment_length(records, blocks) as f64
    } else {
        0.0
    };
    let floor = fraction_bases.floor();
    let minimum = (floor as i64 + i64::from(fraction_bases - floor >= 0.001)).max(1);
    let mut best_score = 0;
    let mut best = Vec::new();
    for (gene, mut hit) in hits {
        let overlap = union_length(&mut hit.intersections);
        if overlap < minimum {
            continue;
        }
        let score = overlap * 2 + i64::from(!allow_multi_overlap && hit.ends == 3);
        if score > best_score {
            best.clear();
            best_score = score;
        }
        if score == best_score {
            best.push(gene);
        }
    }

    match best.as_slice() {
        [] => ExonCall::OverlappingLength,
        [gene] => ExonCall::Assigned(Cow::Borrowed(gene)),
        _ if allow_multi_overlap => {
            best.sort_unstable();
            ExonCall::Assigned(Cow::Owned(best.join(",")))
        }
        _ => ExonCall::Ambiguity,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fc_postprocess::{fill_alignment_blocks_0based, IntronEntry};
    use rust_htslib::bam::record::CigarString;

    #[test]
    fn largest_overlap_uses_union_and_prefers_two_end_hits_without_multi_overlap() {
        let mut bins = IntronChromBins::default();
        bins[0].insert(
            0,
            [(0, 10, "A"), (0, 10, "B"), (10, 15, "B")]
                .into_iter()
                .map(|(start, end, gene)| IntronEntry {
                    start,
                    end,
                    gene_id: gene.into(),
                })
                .collect(),
        );
        let annotation = [Some(bins)];
        let mut first = Record::new();
        first.set_tid(0);
        first.set_flags(99);
        let mut second = Record::new();
        second.set_tid(0);
        second.set_flags(147);
        let records = [first, second];

        // B's first two intersections overlap; the union is 15 rather than 20.
        let blocks = [vec![(0, 10)], vec![(5, 15)]];
        assert_eq!(
            assign_exons(&records, &blocks, &annotation, 1, 1.0, false),
            ExonCall::Assigned(Cow::Borrowed("B")),
        );

        // Once the genes have equal overlap, B wins the extra mate vote.
        let mut annotation = annotation;
        let blocks = [vec![(0, 10)], vec![(10, 15)]];
        annotation[0].as_mut().unwrap()[0].get_mut(&0).unwrap()[1].end = 9;
        let features = annotation[0].as_mut().unwrap()[0].get_mut(&0).unwrap();
        features[2].end = 11;
        assert_eq!(
            assign_exons(&records, &blocks, &annotation, 1, 0.0, false),
            ExonCall::Assigned(Cow::Borrowed("B")),
        );
        assert_eq!(
            assign_exons(&records, &blocks, &annotation, 1, 0.0, true),
            ExonCall::Assigned(Cow::Owned("A,B".into())),
        );
        assert_eq!(
            assign_exons(&records, &blocks, &annotation, 1, 1.0, true),
            ExonCall::OverlappingLength,
        );
    }

    #[test]
    fn cigar_deletions_are_excluded_from_overlap_and_fraction_denominator() {
        let mut bins = IntronChromBins::default();
        bins[0].insert(
            0,
            vec![
                IntronEntry {
                    start: 0,
                    end: 100,
                    gene_id: "G1".into(),
                },
                IntronEntry {
                    start: 100,
                    end: 200,
                    gene_id: "G3".into(),
                },
            ],
        );
        let annotation = [Some(bins)];

        // pos=87 (0-based), 8M5D12M -> [87, 95) in G1 (8bp), [100, 112) in G3 (12bp).
        let mut r_del = Record::new();
        r_del.set_tid(0);
        r_del.set_flags(0);
        r_del.set_pos(87);
        r_del.set(
            b"del",
            Some(&CigarString(vec![
                Cigar::Match(8),
                Cigar::Del(5),
                Cigar::Match(12),
            ])),
            &[b'A'; 20],
            &[30; 20],
        );
        let records = [r_del];
        let mut blocks = [Vec::new()];
        fill_alignment_blocks_0based(&records[0], &mut blocks[0]);
        assert_eq!(blocks[0], [(87, 95), (100, 112)]);
        assert_eq!(
            assign_exons(&records, &blocks, &annotation, 1, 0.0, false),
            ExonCall::Assigned(Cow::Borrowed("G3")),
        );

        // pos=90 (0-based), 5M10D5M -> [90, 95) in G1 (5bp), [105, 110) in G3 (5bp);
        // aligned fragment_length=10, so fracOverlap=0.5 => minimum=5 => Ambiguity (not OverlappingLength).
        let mut r_frac = Record::new();
        r_frac.set_tid(0);
        r_frac.set_flags(0);
        r_frac.set_pos(90);
        r_frac.set(
            b"frac",
            Some(&CigarString(vec![
                Cigar::Match(5),
                Cigar::Del(10),
                Cigar::Match(5),
            ])),
            &[b'A'; 10],
            &[30; 10],
        );
        let records = [r_frac];
        fill_alignment_blocks_0based(&records[0], &mut blocks[0]);
        assert_eq!(blocks[0], [(90, 95), (105, 110)]);
        assert_eq!(
            assign_exons(&records, &blocks, &annotation, 1, 0.5, false),
            ExonCall::Ambiguity,
        );
    }
}
