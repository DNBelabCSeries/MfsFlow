use std::collections::BTreeMap;

use rustc_hash::FxHashMap;

#[derive(Default, Clone, Copy)]
pub(super) struct MateQ30 {
    pub(super) all: (u64, u64),
    pub(super) bc: (u64, u64),
    pub(super) umi: (u64, u64),
    pub(super) cdna: (u64, u64),
}

#[derive(Default)]
pub(super) struct Q30Counters {
    mates: Vec<MateQ30>,
}

impl Q30Counters {
    pub(super) fn mate_mut(&mut self, idx: usize) -> &mut MateQ30 {
        if idx >= self.mates.len() {
            self.mates.resize_with(idx + 1, MateQ30::default);
        }
        &mut self.mates[idx]
    }

    pub(super) fn merge(&mut self, other: &Q30Counters) {
        if other.mates.len() > self.mates.len() {
            self.mates.resize_with(other.mates.len(), MateQ30::default);
        }
        for (dst, src) in self.mates.iter_mut().zip(other.mates.iter()) {
            dst.all.0 += src.all.0;
            dst.all.1 += src.all.1;
            dst.bc.0 += src.bc.0;
            dst.bc.1 += src.bc.1;
            dst.umi.0 += src.umi.0;
            dst.umi.1 += src.umi.1;
            dst.cdna.0 += src.cdna.0;
            dst.cdna.1 += src.cdna.1;
        }
    }

    pub(super) fn to_btree_map(&self) -> BTreeMap<String, (u64, u64)> {
        let mut out = BTreeMap::new();
        for (i, m) in self.mates.iter().enumerate() {
            let label = format!("R{}", i + 1);
            if m.all.0 > 0 {
                out.insert(label.clone(), m.all);
            }
            if m.bc.0 > 0 {
                out.insert(format!("{label}_BC"), m.bc);
            }
            if m.umi.0 > 0 {
                out.insert(format!("{label}_UMI"), m.umi);
            }
            if m.cdna.0 > 0 {
                out.insert(format!("{label}_cDNA"), m.cdna);
            }
        }
        rollup_q30_totals(&mut out);
        out
    }
}

pub(super) fn add_q30_slot(slot: &mut (u64, u64), qual: &[u8]) {
    if qual.is_empty() || qual == b"*" {
        return;
    }
    let q30_count = qual.iter().filter(|&&b| b >= 63).count() as u64;
    slot.0 += qual.len() as u64;
    slot.1 += q30_count;
}

pub(super) fn bc_stats_inc(bc_stats: &mut FxHashMap<Vec<u8>, u64>, bc: &[u8]) {
    if let Some(cnt) = bc_stats.get_mut(bc) {
        *cnt += 1;
    } else {
        bc_stats.insert(bc.to_vec(), 1);
    }
}

fn rollup_q30_totals(q30_stats: &mut BTreeMap<String, (u64, u64)>) {
    for category in ["BC", "UMI", "cDNA"] {
        let suffix = format!("_{category}");
        let mut total_bases = 0u64;
        let mut q30_bases = 0u64;
        let mut found = false;
        for (metric, &(m_total, m_q30)) in q30_stats.iter() {
            if metric.starts_with('R') && metric.ends_with(&suffix) {
                total_bases += m_total;
                q30_bases += m_q30;
                found = true;
            }
        }
        if found {
            q30_stats.insert(category.to_string(), (total_bases, q30_bases));
        }
    }
}
