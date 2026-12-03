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
    global_dist: Vec<u64>,
    gene_dist: Vec<u64>,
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
                let mut all_genes: FxHashSet<usize> = data.umi_exon.keys().copied().collect();
                all_genes.extend(data.umi_intron.keys().copied());

                let mut res_ex = FxHashMap::default();
                let mut res_in = FxHashMap::default();
                let mut res_inex = FxHashMap::default();
                let mut res_corr = FxHashMap::default();
                let mut gene_dist = Vec::new();

                for g_idx in all_genes {
                    let ex_umis = data.umi_exon.get(&g_idx);
                    let in_umis = data.umi_intron.get(&g_idx);
                    let mut total_umis: FxHashMap<UmiKey, u64> = FxHashMap::default();
                    if let Some(m) = ex_umis {
                        for (u, &c) in m {
                            *total_umis.entry(u.clone()).or_insert(0) += c;
                        }
                    }
                    if let Some(m) = in_umis {
                        for (u, &c) in m {
                            *total_umis.entry(u.clone()).or_insert(0) += c;
                        }
                    }
                    if total_umis.is_empty() {
                        continue;
                    }

                    let mapping = cluster_umis(&total_umis, ham_dist);
                    if need_correction_map {
                        let sparse: FxHashMap<UmiKey, UmiKey> = mapping
                            .iter()
                            .filter(|(child, parent)| child != parent)
                            .map(|(child, parent)| (child.clone(), parent.clone()))
                            .collect();
                        res_corr.insert(g_idx, sparse);
                    }

                    let unique_total: FxHashSet<&[u8]> =
                        total_umis.keys().map(|u| mapping[u].as_slice()).collect();
                    res_inex.insert(g_idx, unique_total.len() as u64);

                    if collect_global_umis {
                        let mut canonical_counts: FxHashMap<&[u8], u64> = FxHashMap::default();
                        for (u, &cnt) in &total_umis {
                            *canonical_counts.entry(mapping[u].as_slice()).or_insert(0) += cnt;
                        }
                        gene_dist.extend(canonical_counts.values().copied());
                    }

                    if let Some(m) = ex_umis {
                        let unique_ex: FxHashSet<&[u8]> =
                            m.keys().map(|u| mapping[u].as_slice()).collect();
                        res_ex.insert(g_idx, unique_ex.len() as u64);
                    }
                    if let Some(m) = in_umis {
                        let unique_in: FxHashSet<&[u8]> =
                            m.keys().map(|u| mapping[u].as_slice()).collect();
                        res_in.insert(g_idx, unique_in.len() as u64);
                    }
                }

                let mut global_dist = Vec::new();
                if collect_global_umis && !data.global_umis.is_empty() {
                    let mapping = cluster_umis(&data.global_umis, ham_dist);
                    let mut canonical_counts: FxHashMap<&[u8], u64> = FxHashMap::default();
                    for (u, &cnt) in &data.global_umis {
                        *canonical_counts.entry(mapping[u].as_slice()).or_insert(0) += cnt;
                    }
                    global_dist.extend(canonical_counts.values().copied());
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
            for val in item.global_dist {
                *global_umi_freq.entry(val.to_string()).or_insert(0) += 1;
            }
            for val in item.gene_dist {
                *gene_umi_freq.entry(val.to_string()).or_insert(0) += 1;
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
