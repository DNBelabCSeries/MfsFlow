use std::ops::Range;

use anyhow::{Context, Result};
use rustc_hash::FxHashMap;

use super::input::{validate_mate_ids, MateGroupChunk};
use super::{add_q30_slot, bc_stats_inc, BaseDefinitionSpec, PatternSpec, Q30Counters};

pub(super) fn hamming_within(s1: &[u8], s2: &[u8], limit: usize) -> bool {
    if s1.len() != s2.len() {
        return false;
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

#[inline]
pub(super) fn check_qual(qual: &[u8], max_lowq: usize, phred_cutoff: usize) -> bool {
    let limit = (phred_cutoff + 33) as u8;
    let lowq_count = qual.iter().filter(|&&b| b < limit).count();
    lowq_count < max_lowq
}

#[derive(Clone, Copy)]
pub(super) struct BamPairMeta {
    pub(super) qname: (u32, u32),
    pub(super) layout_pe: bool,
    pub(super) cdna1: (u32, u32),
    pub(super) cdna1_q: (u32, u32),
    pub(super) cdna2: (u32, u32),
    pub(super) cdna2_q: (u32, u32),
    pub(super) bc: (u32, u32),
    pub(super) umi: (u32, u32),
    pub(super) bc_q: (u32, u32),
    pub(super) umi_q: (u32, u32),
}

pub(super) struct FlatBamBatch {
    pub(super) buf: Vec<u8>,
    pub(super) items: Vec<BamPairMeta>,
}

impl FlatBamBatch {
    fn with_capacity(count: usize) -> Self {
        Self {
            buf: Vec::with_capacity(count * 192),
            items: Vec::with_capacity(count),
        }
    }

    pub(super) fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    #[inline]
    fn push_bytes(&mut self, bytes: &[u8]) -> (u32, u32) {
        let start = self.buf.len() as u32;
        self.buf.extend_from_slice(bytes);
        (start, self.buf.len() as u32)
    }

    #[inline]
    fn push_phred_qual(&mut self, qual: &[u8]) -> (u32, u32) {
        let start = self.buf.len() as u32;
        self.buf.extend(qual.iter().map(|&b| b.saturating_sub(33)));
        (start, self.buf.len() as u32)
    }
}

pub(super) struct BatchOutput {
    pub(super) bc_stats: FxHashMap<Vec<u8>, u64>,
    pub(super) q30_counters: Q30Counters,
    pub(super) batch: FlatBamBatch,
}

#[derive(Default)]
struct FilterScratch {
    bc: Vec<u8>,
    bc_q: Vec<u8>,
    umi: Vec<u8>,
    umi_q: Vec<u8>,
    cdna1: Vec<u8>,
    cdna1_q: Vec<u8>,
    cdna2: Vec<u8>,
    cdna2_q: Vec<u8>,
}

impl FilterScratch {
    fn clear_all(&mut self) {
        self.bc.clear();
        self.bc_q.clear();
        self.umi.clear();
        self.umi_q.clear();
        self.cdna1.clear();
        self.cdna1_q.clear();
        self.cdna2.clear();
        self.cdna2_q.clear();
    }
}

pub(super) fn process_mate_chunk_slice(
    chunk: &MateGroupChunk,
    range: Range<usize>,
    base_definitions: &[BaseDefinitionSpec],
    patterns: &[Option<PatternSpec>],
    bc_filter: [usize; 2],
    umi_filter: [usize; 2],
    prepare_bam: bool,
) -> Result<BatchOutput> {
    let mut bc_stats: FxHashMap<Vec<u8>, u64> = FxHashMap::default();
    let mut q30_counters = Q30Counters::default();
    let mut flat = FlatBamBatch::with_capacity(if prepare_bam { range.len() } else { 0 });
    let mut scratch = FilterScratch::default();
    let fixed_bc = chunk.fixed_bc.as_deref().filter(|s| !s.is_empty());

    for idx in range {
        if chunk.mates.len() > 1 {
            validate_mate_ids(&chunk.mates, idx)?;
        }
        scratch.clear_all();
        let mut go_ahead = true;
        let mut layout_pe = false;

        for (i, mate) in chunk.mates.iter().enumerate() {
            let seq = mate.seq(idx);
            let qual = mate.qual(idx);
            let mate_q30 = q30_counters.mate_mut(i);
            add_q30_slot(&mut mate_q30.all, qual);

            let mut ss3_no_pattern = false;
            if let Some(Some(pat)) = patterns.get(i) {
                let pat_bytes = pat.seq.as_bytes();
                if pat_bytes == b"ATTGCGCAATG" {
                    let prefix = if seq.len() >= pat_bytes.len() {
                        &seq[..pat_bytes.len()]
                    } else {
                        seq
                    };
                    if !hamming_within(prefix, pat_bytes, pat.max_mm) {
                        ss3_no_pattern = true;
                    }
                } else if !seq.starts_with(pat_bytes) {
                    go_ahead = false;
                }
            }

            let def = base_definitions
                .get(i)
                .context("Missing base_definition for read mate")?;

            let bc_start = scratch.bc.len();
            for &[start, end] in &def.bc {
                scratch.bc.extend_from_slice(slice_clamped(seq, start, end));
                scratch
                    .bc_q
                    .extend_from_slice(slice_clamped(qual, start, end));
            }
            add_q30_slot(&mut mate_q30.bc, &scratch.bc_q[bc_start..]);

            let umi_start = scratch.umi.len();
            if !ss3_no_pattern {
                for &[start, end] in &def.umi {
                    scratch
                        .umi
                        .extend_from_slice(slice_clamped(seq, start, end));
                    scratch
                        .umi_q
                        .extend_from_slice(slice_clamped(qual, start, end));
                }
            }
            add_q30_slot(&mut mate_q30.umi, &scratch.umi_q[umi_start..]);

            let (cdna_s, cdna_q) = if let Some(&[orig_start, end]) = def.cdna.first() {
                let start = if ss3_no_pattern { 0 } else { orig_start };
                (
                    slice_clamped(seq, start, end),
                    slice_clamped(qual, start, end),
                )
            } else {
                (&[][..], &[][..])
            };
            add_q30_slot(&mut mate_q30.cdna, cdna_q);

            if i == 0 {
                scratch.cdna1.extend_from_slice(cdna_s);
                scratch.cdna1_q.extend_from_slice(cdna_q);
            } else {
                scratch.cdna2.extend_from_slice(cdna_s);
                scratch.cdna2_q.extend_from_slice(cdna_q);
                layout_pe = true;
            }
        }

        if !go_ahead {
            continue;
        }
        if let Some(fixed) = fixed_bc {
            scratch.bc.clear();
            scratch.bc.extend_from_slice(fixed.as_bytes());
            scratch.bc_q.resize(scratch.bc.len(), b'I');
            scratch.bc_q.fill(b'I');
        }
        if !check_qual(&scratch.bc_q, bc_filter[0], bc_filter[1])
            || !check_qual(&scratch.umi_q, umi_filter[0], umi_filter[1])
        {
            continue;
        }

        bc_stats_inc(&mut bc_stats, &scratch.bc);
        if !prepare_bam {
            continue;
        }

        let header = chunk.mates[0].header(idx);
        let raw_rid = header
            .split(|&b| b == b' ' || b == b'\t')
            .next()
            .unwrap_or(header);
        let qname = raw_rid.strip_prefix(b"@").unwrap_or(raw_rid);

        let item = BamPairMeta {
            qname: flat.push_bytes(qname),
            layout_pe,
            cdna1: flat.push_bytes(&scratch.cdna1),
            cdna1_q: flat.push_phred_qual(&scratch.cdna1_q),
            cdna2: if layout_pe {
                flat.push_bytes(&scratch.cdna2)
            } else {
                (0, 0)
            },
            cdna2_q: if layout_pe {
                flat.push_phred_qual(&scratch.cdna2_q)
            } else {
                (0, 0)
            },
            bc: flat.push_bytes(&scratch.bc),
            umi: flat.push_bytes(&scratch.umi),
            bc_q: flat.push_bytes(&scratch.bc_q),
            umi_q: flat.push_bytes(&scratch.umi_q),
        };
        flat.items.push(item);
    }

    Ok(BatchOutput {
        bc_stats,
        q30_counters,
        batch: flat,
    })
}
