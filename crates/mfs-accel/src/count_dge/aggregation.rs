use std::collections::{hash_map::Entry, BTreeMap};
use std::hash::Hash;

use rustc_hash::FxHashMap;

use crate::dge::{BarcodePass1Data, UmiKey};

use super::pass1::{Coverage, InputPass1State};
use super::CountDgeSpec;

pub(super) struct MergedCounts {
    pub(super) total_read_stats: BTreeMap<String, BTreeMap<String, u64>>,
    pub(super) coverage: Vec<Coverage>,
    pub(super) read_exon: FxHashMap<usize, FxHashMap<usize, u64>>,
    pub(super) read_intron: FxHashMap<usize, FxHashMap<usize, u64>>,
    pub(super) read_inex: FxHashMap<usize, FxHashMap<usize, u64>>,
    pub(super) per_bc_pass1: FxHashMap<usize, BarcodePass1Data>,
}

// Adopt collections that have no counterpart instead of rehashing their entries.
fn merge_maps<K: Eq + Hash, V>(
    target: &mut FxHashMap<K, V>,
    mut source: FxHashMap<K, V>,
    mut merge_values: impl FnMut(&mut V, V),
) {
    if source.len() > target.len() {
        std::mem::swap(target, &mut source);
    }
    for (key, value) in source {
        match target.entry(key) {
            Entry::Occupied(mut entry) => merge_values(entry.get_mut(), value),
            Entry::Vacant(entry) => {
                entry.insert(value);
            }
        }
    }
}

fn add_counts<K: Eq + Hash>(target: &mut FxHashMap<K, u64>, source: FxHashMap<K, u64>) {
    merge_maps(target, source, |total, count| *total += count);
}

fn merge_umi_counts(
    barcodes: &mut FxHashMap<usize, BarcodePass1Data>,
    source: FxHashMap<usize, FxHashMap<usize, FxHashMap<UmiKey, u64>>>,
    select: impl Fn(&mut BarcodePass1Data) -> &mut FxHashMap<usize, FxHashMap<UmiKey, u64>>,
) {
    for (barcode, genes) in source {
        let target = select(barcodes.entry(barcode).or_default());
        merge_maps(target, genes, add_counts);
    }
}

pub(super) fn merge_input_counts(
    spec: &CountDgeSpec,
    pass1_states: Vec<InputPass1State>,
) -> MergedCounts {
    let mut total_read_stats: BTreeMap<String, BTreeMap<String, u64>> = BTreeMap::new();
    let mut coverage = Vec::with_capacity(spec.inputs.len());

    let mut read_exon: FxHashMap<usize, FxHashMap<usize, u64>> = FxHashMap::default();
    let mut read_intron: FxHashMap<usize, FxHashMap<usize, u64>> = FxHashMap::default();

    let mut per_bc_pass1: FxHashMap<usize, BarcodePass1Data> = FxHashMap::default();

    for st in pass1_states {
        for (cb, counts) in st.read_stats {
            let dst = total_read_stats.entry(cb).or_default();
            for (k, v) in counts {
                *dst.entry(k.to_string()).or_insert(0) += v;
            }
        }
        coverage.push(st.coverage);

        merge_maps(&mut read_exon, st.read_exon, add_counts);
        merge_maps(&mut read_intron, st.read_intron, add_counts);
        merge_umi_counts(&mut per_bc_pass1, st.umi_exon, |barcode| {
            &mut barcode.umi_exon
        });
        merge_umi_counts(&mut per_bc_pass1, st.umi_intron, |barcode| {
            &mut barcode.umi_intron
        });
        if spec.collect_global_umis {
            for (bc_idx, umap) in st.global_umis {
                add_counts(
                    &mut per_bc_pass1.entry(bc_idx).or_default().global_umis,
                    umap,
                );
            }
        }
    }

    let mut read_inex = FxHashMap::default();
    if spec.count_introns {
        for counts in [&read_exon, &read_intron] {
            for (&barcode, genes) in counts {
                let combined: &mut FxHashMap<usize, u64> = read_inex.entry(barcode).or_default();
                for (&gene, &count) in genes {
                    *combined.entry(gene).or_insert(0) += count;
                }
            }
        }
    }

    if spec.prefiltered_unused_bc_reads > 0 {
        let entry = total_read_stats.entry("__NO_CB__".to_string()).or_default();
        *entry.entry("Unused BC".to_string()).or_insert(0) += spec.prefiltered_unused_bc_reads;
    }

    MergedCounts {
        total_read_stats,
        coverage,
        read_exon,
        read_intron,
        read_inex,
        per_bc_pass1,
    }
}
