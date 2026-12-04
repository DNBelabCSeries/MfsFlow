use anyhow::{Context, Result};
use rayon::prelude::*;
use rayon::ThreadPool;
use rust_htslib::bam::{FetchDefinition, IndexedReader, Read as BamRead, Record};
use rustc_hash::FxHashMap;

use super::partition::balance_tid_chunks;
use super::{aux_str, BarcodePass1Data, DgeSpec, UmiKey};

#[derive(Default)]
struct ContigCounts {
    read_exon: FxHashMap<usize, FxHashMap<usize, u64>>,
    read_intron: FxHashMap<usize, FxHashMap<usize, u64>>,
    umi_exon: FxHashMap<usize, FxHashMap<usize, FxHashMap<UmiKey, u64>>>,
    umi_intron: FxHashMap<usize, FxHashMap<usize, FxHashMap<UmiKey, u64>>>,
    global_umis: FxHashMap<usize, FxHashMap<UmiKey, u64>>,
}

fn is_pair_representative(record: &Record) -> bool {
    if record.is_secondary() || record.is_supplementary() {
        return false;
    }
    if !record.is_paired() {
        return true;
    }
    record.is_first_in_template()
}

pub(super) struct Pass1Counts {
    pub(super) tids_with_loads: Vec<(u32, u64)>,
    pub(super) read_exon: FxHashMap<usize, FxHashMap<usize, u64>>,
    pub(super) read_intron: FxHashMap<usize, FxHashMap<usize, u64>>,
    pub(super) read_inex: FxHashMap<usize, FxHashMap<usize, u64>>,
    pub(super) per_bc_pass1: FxHashMap<usize, BarcodePass1Data>,
}

pub(super) fn count_indexed_bam(
    spec: &DgeSpec,
    pool: &ThreadPool,
    threads: usize,
    bc_to_idx: &FxHashMap<String, usize>,
    gene_to_idx: &FxHashMap<String, usize>,
) -> Result<Pass1Counts> {
    let tids_with_loads: Vec<(u32, u64)> = {
        let mut reader = IndexedReader::from_path(&spec.input_bam)
            .with_context(|| format!("Failed to open indexed BAM {}", spec.input_bam.display()))?;
        let n_targets = reader.header().target_count();
        let idx_stats = reader.index_stats().unwrap_or_default();
        let mut load_map: FxHashMap<i64, u64> = FxHashMap::default();
        for (tid, _len, mapped, _unmapped) in idx_stats {
            load_map.insert(tid, mapped);
        }
        (0..n_targets)
            .map(|tid| (tid, *load_map.get(&(i64::from(tid))).unwrap_or(&0)))
            .collect()
    };

    let ref_chunks = balance_tid_chunks(&tids_with_loads, threads);

    let chunk_results: Vec<ContigCounts> = pool.install(|| {
        ref_chunks
            .par_iter()
            .map(|chunk| -> Result<ContigCounts> {
                let mut reader = IndexedReader::from_path(&spec.input_bam)?;
                let mut local = ContigCounts::default();
                let mut record = Record::new();

                for &tid in chunk {
                    reader.fetch(FetchDefinition::CompleteTid(tid as i32))?;
                    while let Some(res) = reader.read(&mut record) {
                        res?;
                        if !is_pair_representative(&record) || record.is_unmapped() {
                            continue;
                        }
                        let bc_idx = match aux_str(&record, b"CB").and_then(|b| bc_to_idx.get(b)) {
                            Some(&idx) => idx,
                            None => continue,
                        };

                        if spec.collect_global_umis {
                            let umi_key = aux_str(&record, b"UR")
                                .filter(|s| !s.is_empty())
                                .map(|s| UmiKey::from_bytes(s.as_bytes()));
                            if let Some(ref u) = umi_key {
                                *local
                                    .global_umis
                                    .entry(bc_idx)
                                    .or_default()
                                    .entry(u.clone())
                                    .or_insert(0) += 1;
                            }
                            let gene_idx =
                                match aux_str(&record, b"GX").and_then(|g| gene_to_idx.get(g)) {
                                    Some(&idx) => idx,
                                    None => continue,
                                };
                            let is_intron = match aux_str(&record, b"RE") {
                                Some("N") => true,
                                Some("E") | None => false,
                                Some(_) => continue,
                            };
                            if !spec.count_introns && is_intron {
                                continue;
                            }
                            let read_target = if is_intron {
                                &mut local.read_intron
                            } else {
                                &mut local.read_exon
                            };
                            *read_target
                                .entry(bc_idx)
                                .or_default()
                                .entry(gene_idx)
                                .or_insert(0) += 1;

                            if let Some(u) = umi_key {
                                let umi_target = if is_intron {
                                    &mut local.umi_intron
                                } else {
                                    &mut local.umi_exon
                                };
                                *umi_target
                                    .entry(bc_idx)
                                    .or_default()
                                    .entry(gene_idx)
                                    .or_default()
                                    .entry(u)
                                    .or_insert(0) += 1;
                            }
                        } else {
                            let gene_idx =
                                match aux_str(&record, b"GX").and_then(|g| gene_to_idx.get(g)) {
                                    Some(&idx) => idx,
                                    None => continue,
                                };
                            let is_intron = match aux_str(&record, b"RE") {
                                Some("N") => true,
                                Some("E") | None => false,
                                Some(_) => continue,
                            };
                            if !spec.count_introns && is_intron {
                                continue;
                            }
                            let read_target = if is_intron {
                                &mut local.read_intron
                            } else {
                                &mut local.read_exon
                            };
                            *read_target
                                .entry(bc_idx)
                                .or_default()
                                .entry(gene_idx)
                                .or_insert(0) += 1;

                            if let Some(umi_str) = aux_str(&record, b"UR").filter(|s| !s.is_empty())
                            {
                                let u = UmiKey::from_bytes(umi_str.as_bytes());
                                let umi_target = if is_intron {
                                    &mut local.umi_intron
                                } else {
                                    &mut local.umi_exon
                                };
                                *umi_target
                                    .entry(bc_idx)
                                    .or_default()
                                    .entry(gene_idx)
                                    .or_default()
                                    .entry(u)
                                    .or_insert(0) += 1;
                            }
                        }
                    }
                }
                Ok(local)
            })
            .collect::<Result<Vec<ContigCounts>>>()
    })?;

    let mut read_exon: FxHashMap<usize, FxHashMap<usize, u64>> = FxHashMap::default();
    let mut read_intron: FxHashMap<usize, FxHashMap<usize, u64>> = FxHashMap::default();
    let mut read_inex: FxHashMap<usize, FxHashMap<usize, u64>> = FxHashMap::default();
    let mut per_bc_pass1: FxHashMap<usize, BarcodePass1Data> = FxHashMap::default();

    for chunk in chunk_results {
        for (bc_idx, gmap) in chunk.read_exon {
            let ex_entry = read_exon.entry(bc_idx).or_default();
            let inex_entry = read_inex.entry(bc_idx).or_default();
            for (g_idx, cnt) in gmap {
                *ex_entry.entry(g_idx).or_insert(0) += cnt;
                *inex_entry.entry(g_idx).or_insert(0) += cnt;
            }
        }
        for (bc_idx, gmap) in chunk.read_intron {
            let in_entry = read_intron.entry(bc_idx).or_default();
            let inex_entry = read_inex.entry(bc_idx).or_default();
            for (g_idx, cnt) in gmap {
                *in_entry.entry(g_idx).or_insert(0) += cnt;
                *inex_entry.entry(g_idx).or_insert(0) += cnt;
            }
        }
        for (bc_idx, gmap) in chunk.umi_exon {
            let entry = per_bc_pass1
                .entry(bc_idx)
                .or_insert_with(|| BarcodePass1Data {
                    umi_exon: FxHashMap::default(),
                    umi_intron: FxHashMap::default(),
                    global_umis: FxHashMap::default(),
                });
            for (g_idx, umap) in gmap {
                let g_target = entry.umi_exon.entry(g_idx).or_default();
                for (u, cnt) in umap {
                    *g_target.entry(u).or_insert(0) += cnt;
                }
            }
        }
        for (bc_idx, gmap) in chunk.umi_intron {
            let entry = per_bc_pass1
                .entry(bc_idx)
                .or_insert_with(|| BarcodePass1Data {
                    umi_exon: FxHashMap::default(),
                    umi_intron: FxHashMap::default(),
                    global_umis: FxHashMap::default(),
                });
            for (g_idx, umap) in gmap {
                let g_target = entry.umi_intron.entry(g_idx).or_default();
                for (u, cnt) in umap {
                    *g_target.entry(u).or_insert(0) += cnt;
                }
            }
        }
        if spec.collect_global_umis {
            for (bc_idx, umap) in chunk.global_umis {
                let entry = per_bc_pass1
                    .entry(bc_idx)
                    .or_insert_with(|| BarcodePass1Data {
                        umi_exon: FxHashMap::default(),
                        umi_intron: FxHashMap::default(),
                        global_umis: FxHashMap::default(),
                    });
                for (u, cnt) in umap {
                    *entry.global_umis.entry(u).or_insert(0) += cnt;
                }
            }
        }
    }

    Ok(Pass1Counts {
        tids_with_loads,
        read_exon,
        read_intron,
        read_inex,
        per_bc_pass1,
    })
}
