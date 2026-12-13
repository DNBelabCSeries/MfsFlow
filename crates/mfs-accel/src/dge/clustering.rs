use std::collections::BTreeMap;

use rayon::prelude::*;
use rayon::ThreadPool;
use rustc_hash::{FxHashMap, FxHashSet};

use super::{cluster_umis, CorrectionMap, UmiKey};

#[derive(Default)]
pub(crate) struct BarcodePass1Data {
    pub(crate) umi_exon: FxHashMap<usize, FxHashMap<UmiKey, u64>>,
    pub(crate) umi_intron: FxHashMap<usize, FxHashMap<UmiKey, u64>>,
    pub(crate) global_umis: FxHashMap<UmiKey, u64>,
}

struct ClusteredBarcodeResult {
    bc_idx: usize,
    umi_exon: FxHashMap<usize, u64>,
    umi_intron: FxHashMap<usize, u64>,
    umi_inex: FxHashMap<usize, u64>,
    corrections: FxHashMap<usize, FxHashMap<UmiKey, UmiKey>>,
    global_dist: FxHashMap<u64, u64>,
    gene_dist: FxHashMap<u64, u64>,
}

pub(crate) struct ClusteredUmis {
    pub(crate) umi_exon_counts: FxHashMap<usize, FxHashMap<usize, u64>>,
    pub(crate) umi_intron_counts: FxHashMap<usize, FxHashMap<usize, u64>>,
    pub(crate) umi_inex_counts: FxHashMap<usize, FxHashMap<usize, u64>>,
    pub(crate) correction_map: CorrectionMap,
    pub(crate) global_umi_freq: BTreeMap<String, u64>,
    pub(crate) gene_umi_freq: BTreeMap<String, u64>,
}

pub(crate) fn cluster_barcodes(
    pool: &ThreadPool,
    per_bc_pass1: FxHashMap<usize, BarcodePass1Data>,
    ham_dist: usize,
    collect_global_umis: bool,
    need_correction_map: bool,
) -> ClusteredUmis {
    let bc_tasks: Vec<(usize, BarcodePass1Data)> = per_bc_pass1.into_iter().collect();

    let clustered: Vec<ClusteredBarcodeResult> = pool.install(|| {
        bc_tasks
            .into_par_iter()
            .map(|(bc_idx, data)| {
                let mut introns = data.umi_intron;
                let mut res_ex = FxHashMap::default();
                let mut res_in = FxHashMap::default();
                let mut res_inex = FxHashMap::default();
                let mut res_corr = FxHashMap::default();
                let mut gene_dist = FxHashMap::default();

                // Consume each gene once. Only mixed genes need a union of both tables.
                let mut process =
                    |g_idx: usize,
                     ex: Option<FxHashMap<UmiKey, u64>>,
                     intr: Option<FxHashMap<UmiKey, u64>>| {
                        let mut union = FxHashMap::default();
                        let total = match (&ex, &intr) {
                            (Some(e), Some(i)) => {
                                union.clone_from(e);
                                for (u, n) in i {
                                    *union.entry(u.clone()).or_default() += n;
                                }
                                &union
                            }
                            (Some(m), None) | (None, Some(m)) => m,
                            _ => return,
                        };
                        if total.is_empty() {
                            return;
                        }
                        let mapping = if ham_dist == 0 || total.len() == 1 {
                            None
                        } else {
                            Some(cluster_umis(total, ham_dist))
                        };
                        let n = if let Some(map) = &mapping {
                            if collect_global_umis {
                                tally(total, map, &mut gene_dist)
                            } else {
                                map.values().collect::<FxHashSet<_>>().len()
                            }
                        } else {
                            if collect_global_umis {
                                for &v in total.values() {
                                    *gene_dist.entry(v).or_insert(0) += 1;
                                }
                            }
                            total.len()
                        };
                        res_inex.insert(g_idx, n as u64);
                        let count = |m: &FxHashMap<UmiKey, u64>| match &mapping {
                            Some(map) if m.len() != total.len() => {
                                m.keys().map(|k| &map[k]).collect::<FxHashSet<_>>().len()
                            }
                            _ if m.len() == total.len() => n,
                            _ => m.len(),
                        };
                        if let Some(m) = &ex {
                            res_ex.insert(g_idx, count(m) as u64);
                        }
                        if let Some(m) = &intr {
                            res_in.insert(g_idx, count(m) as u64);
                        }
                        if need_correction_map {
                            // An empty map still marks a gene whose raw UB is valid.
                            let sparse = mapping
                                .into_iter()
                                .flatten()
                                .filter(|(child, parent)| child != parent)
                                .collect();
                            res_corr.insert(g_idx, sparse);
                        }
                    };
                for (g, m) in data.umi_exon {
                    process(g, Some(m), introns.remove(&g));
                }
                for (g, m) in introns {
                    process(g, None, Some(m));
                }
                let mut global_dist = FxHashMap::default();
                if collect_global_umis && !data.global_umis.is_empty() {
                    if ham_dist == 0 || data.global_umis.len() == 1 {
                        for &reads in data.global_umis.values() {
                            *global_dist.entry(reads).or_insert(0) += 1;
                        }
                    } else {
                        let mapping = cluster_umis(&data.global_umis, ham_dist);
                        tally(&data.global_umis, &mapping, &mut global_dist);
                    }
                }

                ClusteredBarcodeResult {
                    bc_idx,
                    umi_exon: res_ex,
                    umi_intron: res_in,
                    umi_inex: res_inex,
                    corrections: res_corr,
                    global_dist,
                    gene_dist,
                }
            })
            .collect()
    });

    let mut umi_exon_counts: FxHashMap<usize, FxHashMap<usize, u64>> = FxHashMap::default();
    let mut umi_intron_counts: FxHashMap<usize, FxHashMap<usize, u64>> = FxHashMap::default();
    let mut umi_inex_counts: FxHashMap<usize, FxHashMap<usize, u64>> = FxHashMap::default();
    let mut correction_map: CorrectionMap = FxHashMap::default();
    let mut global_umi_freq: BTreeMap<String, u64> = BTreeMap::new();
    let mut gene_umi_freq: BTreeMap<String, u64> = BTreeMap::new();

    for item in clustered {
        if !item.umi_exon.is_empty() {
            umi_exon_counts.insert(item.bc_idx, item.umi_exon);
        }
        if !item.umi_intron.is_empty() {
            umi_intron_counts.insert(item.bc_idx, item.umi_intron);
        }
        if !item.umi_inex.is_empty() {
            umi_inex_counts.insert(item.bc_idx, item.umi_inex);
        }
        if need_correction_map && !item.corrections.is_empty() {
            correction_map.insert(item.bc_idx, item.corrections);
        }
        if collect_global_umis {
            for (val, frequency) in item.global_dist {
                *global_umi_freq.entry(val.to_string()).or_insert(0) += frequency;
            }
            for (val, frequency) in item.gene_dist {
                *gene_umi_freq.entry(val.to_string()).or_insert(0) += frequency;
            }
        }
    }

    ClusteredUmis {
        umi_exon_counts,
        umi_intron_counts,
        umi_inex_counts,
        correction_map,
        global_umi_freq,
        gene_umi_freq,
    }
}

fn tally(
    counts: &FxHashMap<UmiKey, u64>,
    mapping: &FxHashMap<UmiKey, UmiKey>,
    dist: &mut FxHashMap<u64, u64>,
) -> usize {
    let mut canonical: FxHashMap<&UmiKey, u64> = FxHashMap::default();
    for (key, n) in counts {
        *canonical.entry(&mapping[key]).or_default() += n;
    }
    for &v in canonical.values() {
        *dist.entry(v).or_default() += 1;
    }
    canonical.len()
}
