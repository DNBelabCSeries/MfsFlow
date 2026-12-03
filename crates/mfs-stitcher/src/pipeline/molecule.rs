use std::collections::{HashMap, HashSet};

use anyhow::Result;
use rust_htslib::bam;
use rust_htslib::bam::record::{Aux, Cigar, CigarString};

use crate::cigar::build_cigar;
use crate::consensus::{call_consensus, BaseAccumulator};
use crate::interval::{Interval, IntervalSet};
use crate::isoform::find_compatible_transcripts;
use crate::matrix::MoleculeSummary;

use super::alignment::collect_molecule_reads;
use super::{GeneBatch, GeneInfo, GeneProcessingContext};

/// Process a single gene's reads and return stitched BAM records and molecule summaries
pub(super) fn process_single_gene(
    reader: &mut bam::IndexedReader,
    gene: &GeneInfo,
    context: &GeneProcessingContext<'_>,
) -> Result<GeneBatch> {
    let config = context.config;
    let umi_tag_bytes = config.umi_tag.as_bytes();
    let read_dict = collect_molecule_reads(reader, gene, context)?;

    let mut out_records = Vec::new();
    let mut out_summaries = Vec::new();

    for ((cell, umi), mol) in read_dict {
        if mol.is_empty() {
            continue;
        }

        let n_read1 = mol.iter().filter(|r| r.is_read1).count();
        if !config.single_end && n_read1 == 0 {
            continue;
        }

        // Keep one qname map with two classification bits instead of three
        // separate HashSets.  ReadData stores compact per-gene qname IDs, so
        // this pass hashes integers rather than cloning or hashing qname text.
        let mut qname_flags: HashMap<u32, u8> = HashMap::new();
        let mut rev_count = 0;
        let mut fwd_count = 0;

        let mut all_pos_set: HashSet<i64> = HashSet::new();
        let mut all_skipped: Vec<Interval> = Vec::new();

        for r in &mol {
            let flags = qname_flags.entry(r.qname_id).or_insert(0);
            if r.is_exonic {
                *flags |= 0b01;
            }
            if r.is_intronic {
                *flags |= 0b10;
            }
            if config.single_end || r.is_read1 {
                if r.is_reverse {
                    rev_count += 1;
                } else {
                    fwd_count += 1;
                }
            }
            for b in &r.aligned_bases {
                all_pos_set.insert(b.pos);
            }
            all_skipped.extend_from_slice(&r.skipped_intervals);
        }

        if all_pos_set.is_empty() {
            continue;
        }

        let n_reads = qname_flags.len() as i32;
        let n_exonic = qname_flags
            .values()
            .filter(|flags| **flags & 0b01 != 0)
            .count() as i32;
        let n_intronic = qname_flags
            .values()
            .filter(|flags| **flags & 0b10 != 0)
            .count() as i32;
        let is_reverse = rev_count >= fwd_count;

        let mut sorted_ref: Vec<i64> = all_pos_set.into_iter().collect();
        sorted_ref.sort_unstable();

        // Map position to index for accumulator
        let mut accumulators = vec![BaseAccumulator::new(); sorted_ref.len()];

        for r in &mol {
            for b in &r.aligned_bases {
                if let Ok(idx) = sorted_ref.binary_search(&b.pos) {
                    accumulators[idx].add_read_base(b.base, b.qual, context.tables);
                }
            }
        }

        let (seq, qual) = call_consensus(&accumulators);

        let ref_intervals = IntervalSet::from_positions(&sorted_ref);
        let skipped_intervals = IntervalSet::from_intervals(all_skipped);

        let cigar_res = match build_cigar(&ref_intervals, &skipped_intervals) {
            Some(c) => c,
            None => continue,
        };

        // Construct htslib CIGAR
        let mut hts_cigar = Vec::with_capacity(cigar_res.ops.len());
        for op in &cigar_res.ops {
            match op.op {
                'M' => hts_cigar.push(Cigar::Match(op.len)),
                'N' => hts_cigar.push(Cigar::RefSkip(op.len)),
                'D' => hts_cigar.push(Cigar::Del(op.len)),
                _ => {}
            }
        }
        let cigar_string = CigarString(hts_cigar);

        let mut out_rec = bam::Record::new();
        let qname = format!("{}:{}:{}", cell, gene.gene_id, umi);
        let pos_0based = cigar_res.pos_0based;

        out_rec.set(qname.as_bytes(), Some(&cigar_string), &seq, &qual);

        out_rec.set_tid(gene.tid as i32);
        out_rec.set_pos(pos_0based);
        out_rec.set_mapq(255);
        if is_reverse {
            out_rec.set_flags(16);
        } else {
            out_rec.set_flags(0);
        }

        // Tags
        let _ = out_rec.push_aux(b"NR", Aux::I32(n_reads));
        let _ = out_rec.push_aux(b"ER", Aux::I32(n_exonic));
        let _ = out_rec.push_aux(b"IR", Aux::I32(n_intronic));
        let _ = out_rec.push_aux(b"CB", Aux::String(&cell));
        let _ = out_rec.push_aux(b"GX", Aux::String(&gene.gene_id));
        let _ = out_rec.push_aux(umi_tag_bytes, Aux::String(&umi));

        if cigar_res.conflict {
            let _ = out_rec.push_aux(b"NC", Aux::I32(cigar_res.n_conflict as i32));
        }

        let mut ct_opt = None;
        if !config.skip_iso {
            if let Some(ct) = find_compatible_transcripts(
                &gene.gene_id,
                &ref_intervals,
                &skipped_intervals,
                context.isoform_map,
                context.refskip_map,
            ) {
                let _ = out_rec.push_aux(b"CT", Aux::String(&ct));
                ct_opt = Some(ct);
            }
        }

        out_records.push(out_rec);
        if context.collect_quantification {
            out_summaries.push(MoleculeSummary {
                cell: cell.clone(),
                gene: gene.gene_id.clone(),
                umi: umi.clone(),
                transcripts: ct_opt.map(|s| {
                    s.split(',')
                        .map(|x| x.trim().to_string())
                        .filter(|x| !x.is_empty())
                        .collect()
                }),
                reads: n_reads,
            });
        }
    }

    Ok((out_records, out_summaries))
}
