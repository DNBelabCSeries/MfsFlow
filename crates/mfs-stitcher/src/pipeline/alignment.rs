use std::collections::HashMap;

use anyhow::{Context, Result};
use rust_htslib::bam::record::{Aux, Cigar};
use rust_htslib::bam::{self, Read};

use crate::interval::Interval;

#[derive(Debug, Clone)]
pub(super) struct AlignedBase {
    pub(super) pos: i64,
    pub(super) base: u8,
    pub(super) qual: u8,
}

pub(super) struct ReadData {
    pub(super) qname_id: u32,
    pub(super) is_read1: bool,
    pub(super) is_reverse: bool,
    pub(super) is_exonic: bool,
    pub(super) is_intronic: bool,
    pub(super) aligned_bases: Vec<AlignedBase>,
    pub(super) skipped_intervals: Vec<Interval>,
}

/// Dual-cursor alignment extractor: synchronizes CIGAR operations with query sequence and quality scores.
/// Correctly handles SoftClip (S) and Insertion (I) without coordinate-sequence desynchronization,
/// and handles Deletion (D) and RefSkip (N) without misaligning query bases.
pub(super) fn extract_alignment(record: &bam::Record) -> (Vec<AlignedBase>, Vec<Interval>) {
    let mut aligned = Vec::with_capacity(record.seq_len());
    let mut skipped = Vec::new();

    let seq = record.seq().as_bytes();
    let qual = record.qual();
    let mut curr_ref = record.pos();
    let mut read_idx = 0usize;

    for op in record.cigar().iter() {
        match op {
            Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) => {
                let l = *len as usize;
                for _ in 0..l {
                    if read_idx < seq.len() {
                        aligned.push(AlignedBase {
                            pos: curr_ref,
                            base: seq[read_idx],
                            qual: qual[read_idx],
                        });
                        read_idx += 1;
                        curr_ref += 1;
                    }
                }
            }
            Cigar::Ins(len) => {
                // Consumes query sequence only
                read_idx += *len as usize;
            }
            Cigar::SoftClip(len) => {
                // Consumes query sequence only
                read_idx += *len as usize;
            }
            Cigar::Del(len) => {
                // Consumes reference coordinate only
                curr_ref += *len as i64;
            }
            Cigar::RefSkip(len) => {
                // Consumes reference coordinate only (intron junction)
                let l = *len as i64;
                if l > 0 {
                    skipped.push(Interval::new(curr_ref, curr_ref + l - 1));
                    curr_ref += l;
                }
            }
            Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }

    (aligned, skipped)
}

type MoleculeReads = HashMap<(String, String), Vec<ReadData>>;

pub(super) fn collect_molecule_reads(
    reader: &mut bam::IndexedReader,
    gene: &super::GeneInfo,
    context: &super::GeneProcessingContext<'_>,
) -> Result<MoleculeReads> {
    let config = context.config;
    let start_pos = (gene.start - 1).max(0);
    let end_pos = gene.end;

    reader
        .fetch((gene.tid, start_pos, end_pos))
        .with_context(|| {
            format!(
                "Failed to fetch BAM region for gene {} (tid={}, {}-{})",
                gene.gene_id, gene.tid, start_pos, end_pos
            )
        })?;

    let cell_tag_bytes = config.cell_tag.as_bytes();
    let umi_tag_bytes = config.umi_tag.as_bytes();

    let mut read_dict: HashMap<(String, String), Vec<ReadData>> = HashMap::new();
    let mut qname_ids: HashMap<Vec<u8>, u32> = HashMap::new();

    let mut record = bam::Record::new();
    while let Some(res) = reader.read(&mut record) {
        res.with_context(|| format!("Error reading BAM record in gene {}", gene.gene_id))?;

        if record.is_unmapped() {
            continue;
        }

        // Match the Python/zUMIs counting contract: secondary and supplementary
        // alignments are not independent molecules. Duplicate/QC flags are left
        // untouched because upstream filtering owns that policy.
        if record.is_secondary() || record.is_supplementary() {
            continue;
        }

        if !config.single_end
            && (!record.is_paired() || record.is_mate_unmapped() || !record.is_proper_pair())
        {
            continue;
        }

        // Cell tag check
        let cell = match record.aux(cell_tag_bytes) {
            Ok(Aux::String(s)) => s.to_string(),
            _ => continue,
        };

        if let Some(set) = context.cell_set {
            if !set.contains(&cell) {
                continue;
            }
        }

        // UMI tag check
        let umi = match record.aux(umi_tag_bytes) {
            Ok(Aux::String(s)) => {
                let s = s.trim();
                if s.is_empty() {
                    continue;
                }
                s.to_string()
            }
            _ => continue,
        };

        // Gene assignment check
        let (is_exonic, gene_exon) = match record.aux(b"GE") {
            Ok(Aux::String(s)) => (true, Some(s)),
            _ => match (record.aux(b"GX"), record.aux(b"RE")) {
                (Ok(Aux::String(gx)), Ok(Aux::Char(b'E') | Aux::String("E"))) => (true, Some(gx)),
                _ => (false, None),
            },
        };

        let (is_intronic, gene_intron) = match record.aux(b"GI") {
            Ok(Aux::String(s)) => (true, Some(s)),
            _ => match (record.aux(b"GX"), record.aux(b"RE")) {
                (Ok(Aux::String(gx)), Ok(Aux::Char(b'N') | Aux::String("N"))) => (true, Some(gx)),
                _ => (false, None),
            },
        };

        let assigned_gene = match (gene_exon, gene_intron) {
            (Some(e), Some(i)) => {
                if e == i {
                    Some(e)
                } else {
                    None
                }
            }
            (Some(e), None) => Some(e),
            (None, Some(i)) => Some(i),
            (None, None) => None,
        };

        let assigned = match assigned_gene {
            Some(g) => g,
            None => continue,
        };

        if assigned != gene.gene_id {
            continue;
        }

        let (aligned_bases, skipped) = extract_alignment(&record);
        if aligned_bases.is_empty() {
            continue;
        }

        let qname_id = match qname_ids.get(record.qname()) {
            Some(&id) => id,
            None => {
                let id = qname_ids.len() as u32;
                qname_ids.insert(record.qname().to_vec(), id);
                id
            }
        };

        let r_data = ReadData {
            qname_id,
            is_read1: record.is_first_in_template(),
            is_reverse: record.is_reverse(),
            is_exonic,
            is_intronic,
            aligned_bases,
            skipped_intervals: skipped,
        };

        read_dict.entry((cell, umi)).or_default().push(r_data);
    }

    // ReadData keeps only compact IDs after ingestion; release the original
    // qname strings before the per-molecule consensus pass.
    drop(qname_ids);

    Ok(read_dict)
}
