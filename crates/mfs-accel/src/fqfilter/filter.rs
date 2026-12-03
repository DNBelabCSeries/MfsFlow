use anyhow::{Context, Result};
use rustc_hash::FxHashMap;

use super::{
    add_q30_slot, bc_stats_inc, BaseDefinitionSpec, FastqRecord, PatternSpec, Q30Counters,
};

pub(super) fn hamming_within(s1: &[u8], s2: &[u8], limit: usize) -> bool {
    if s1.len() != s2.len() {
        return s1.len() <= limit;
    }
    let mut dist = 0usize;
    for (&a, &b) in s1.iter().zip(s2.iter()) {
        if a != b {
            dist += 1;
            if dist > limit {
                return false;
            }
        }
    }
    true
}

fn slice_clamped(bytes: &[u8], start: usize, end: usize) -> &[u8] {
    let s = start.min(bytes.len());
    let e = end.min(bytes.len());
    if s >= e {
        &[]
    } else {
        &bytes[s..e]
    }
}

pub(super) struct ExtractedRead {
    pub(super) bc_seq: Vec<u8>,
    pub(super) bc_qual: Vec<u8>,
    pub(super) umi_seq: Vec<u8>,
    pub(super) umi_qual: Vec<u8>,
    pub(super) cdna_seq: Vec<u8>,
    pub(super) cdna_qual: Vec<u8>,
}

pub(super) fn extract_seq(
    seq: &[u8],
    qual: &[u8],
    def: &BaseDefinitionSpec,
    ss3_no_pattern: bool,
) -> ExtractedRead {
    let mut bc_seq = Vec::new();
    let mut bc_qual = Vec::new();
    for &[start, end] in &def.bc {
        bc_seq.extend_from_slice(slice_clamped(seq, start, end));
        bc_qual.extend_from_slice(slice_clamped(qual, start, end));
    }

    let mut umi_seq = Vec::new();
    let mut umi_qual = Vec::new();
    if !ss3_no_pattern {
        for &[start, end] in &def.umi {
            umi_seq.extend_from_slice(slice_clamped(seq, start, end));
            umi_qual.extend_from_slice(slice_clamped(qual, start, end));
        }
    }

    let (cdna_seq, cdna_qual) = if let Some(&[orig_start, end]) = def.cdna.first() {
        let start = if ss3_no_pattern { 0 } else { orig_start };
        (
            slice_clamped(seq, start, end).to_vec(),
            slice_clamped(qual, start, end).to_vec(),
        )
    } else {
        (Vec::new(), Vec::new())
    };

    ExtractedRead {
        bc_seq,
        bc_qual,
        umi_seq,
        umi_qual,
        cdna_seq,
        cdna_qual,
    }
}

pub(super) fn check_qual(qual: &[u8], max_lowq: usize, phred_cutoff: usize) -> bool {
    let limit = (phred_cutoff + 33) as u8;
    let lowq_count = qual.iter().filter(|&&b| b < limit).count();
    lowq_count < max_lowq
}

pub(super) struct PreparedBamPair {
    pub(super) qname: Vec<u8>,
    pub(super) layout_pe: bool,
    pub(super) cdna1: Vec<u8>,
    pub(super) cdna1_q: Vec<u8>,
    pub(super) cdna2: Vec<u8>,
    pub(super) cdna2_q: Vec<u8>,
    pub(super) bc: String,
    pub(super) umi: String,
    pub(super) bc_q: String,
    pub(super) umi_q: String,
}

pub(super) struct BatchOutput {
    pub(super) bc_stats: FxHashMap<Vec<u8>, u64>,
    pub(super) q30_counters: Q30Counters,
    pub(super) records: Vec<PreparedBamPair>,
}

pub(super) fn process_batch(
    batch: &[(Vec<FastqRecord>, Option<String>)],
    base_definitions: &[BaseDefinitionSpec],
    patterns: &[Option<PatternSpec>],
    bc_filter: [usize; 2],
    umi_filter: [usize; 2],
) -> Result<BatchOutput> {
    let mut bc_stats: FxHashMap<Vec<u8>, u64> = FxHashMap::default();
    let mut q30_counters = Q30Counters::default();
    let mut prepared = Vec::with_capacity(batch.len());

    let mut final_bc = Vec::new();
    let mut final_bc_q = Vec::new();
    let mut final_umi = Vec::new();
    let mut final_umi_q = Vec::new();

    for (records, fixed_bc) in batch {
        final_bc.clear();
        final_bc_q.clear();
        final_umi.clear();
        final_umi_q.clear();
        let mut final_cdna1 = Vec::new();
        let mut final_cdna1_q = Vec::new();
        let mut final_cdna2 = Vec::new();
        let mut final_cdna2_q = Vec::new();
        let mut go_ahead = true;
        let mut layout_pe = false;

        for (i, rec) in records.iter().enumerate() {
            let mate_q30 = q30_counters.mate_mut(i);
            add_q30_slot(&mut mate_q30.all, &rec.qual);

            let mut ss3_no_pattern = false;
            if let Some(Some(pat)) = patterns.get(i) {
                let pat_bytes = pat.seq.as_bytes();
                if pat_bytes == b"ATTGCGCAATG" {
                    let prefix = if rec.seq.len() >= pat_bytes.len() {
                        &rec.seq[..pat_bytes.len()]
                    } else {
                        &rec.seq[..]
                    };
                    if !hamming_within(prefix, pat_bytes, pat.max_mm) {
                        ss3_no_pattern = true;
                    }
                } else if !rec.seq.starts_with(pat_bytes) {
                    go_ahead = false;
                }
            }

            let def = base_definitions
                .get(i)
                .context("Missing base_definition for read mate")?;
            let extracted = extract_seq(&rec.seq, &rec.qual, def, ss3_no_pattern);

            add_q30_slot(&mut mate_q30.bc, &extracted.bc_qual);
            add_q30_slot(&mut mate_q30.umi, &extracted.umi_qual);
            add_q30_slot(&mut mate_q30.cdna, &extracted.cdna_qual);

            final_bc.extend_from_slice(&extracted.bc_seq);
            final_bc_q.extend_from_slice(&extracted.bc_qual);
            final_umi.extend_from_slice(&extracted.umi_seq);
            final_umi_q.extend_from_slice(&extracted.umi_qual);

            if i == 0 {
                final_cdna1 = extracted.cdna_seq;
                final_cdna1_q = extracted.cdna_qual;
            } else {
                final_cdna2 = extracted.cdna_seq;
                final_cdna2_q = extracted.cdna_qual;
                layout_pe = true;
            }
        }

        if !go_ahead {
            continue;
        }
        if let Some(fixed) = fixed_bc {
            if !fixed.is_empty() {
                final_bc.clear();
                final_bc.extend_from_slice(fixed.as_bytes());
                final_bc_q.resize(final_bc.len(), b'I');
                final_bc_q.fill(b'I');
            }
        }
        if !check_qual(&final_bc_q, bc_filter[0], bc_filter[1])
            || !check_qual(&final_umi_q, umi_filter[0], umi_filter[1])
        {
            continue;
        }

        bc_stats_inc(&mut bc_stats, &final_bc);

        let raw_rid = records[0]
            .header
            .split(|&b| b == b' ' || b == b'\t')
            .next()
            .unwrap_or(&records[0].header);
        let qname = raw_rid.strip_prefix(b"@").unwrap_or(raw_rid).to_vec();

        prepared.push(PreparedBamPair {
            qname,
            layout_pe,
            cdna1: final_cdna1,
            cdna1_q: final_cdna1_q,
            cdna2: final_cdna2,
            cdna2_q: final_cdna2_q,
            bc: String::from_utf8_lossy(&final_bc).into_owned(),
            umi: String::from_utf8_lossy(&final_umi).into_owned(),
            bc_q: String::from_utf8_lossy(&final_bc_q).into_owned(),
            umi_q: String::from_utf8_lossy(&final_umi_q).into_owned(),
        });
    }

    Ok(BatchOutput {
        bc_stats,
        q30_counters,
        records: prepared,
    })
}
