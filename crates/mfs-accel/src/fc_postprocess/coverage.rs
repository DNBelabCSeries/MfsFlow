use blake2::digest::consts::U8;
use blake2::{Blake2b, Digest};
use rustc_hash::{FxHashMap, FxHashSet};

use super::annotation::GENEBODY_BIN_SIZE;
use super::GeneModel;

type Blake2b64 = Blake2b<U8>;

pub(crate) fn should_sample_for_coverage(
    qname: &[u8],
    cov_prefix: &[u8],
    sample_fraction: f64,
) -> bool {
    if sample_fraction >= 1.0 {
        return true;
    }
    if sample_fraction <= 0.0 {
        return false;
    }
    let mut hasher = Blake2b64::new();
    hasher.update(cov_prefix);
    hasher.update(qname);
    let digest = hasher.finalize();
    let mut bytes = [0u8; 8];
    bytes.copy_from_slice(&digest[..8]);
    let value = u64::from_be_bytes(bytes);
    const POW2_64: f64 = 18_446_744_073_709_551_616.0;
    ((value as f64) / POW2_64) < sample_fraction
}

pub(super) fn project_blocks_to_gene_body(
    model: &GeneModel,
    blocks: &[(i64, i64)],
) -> (i64, [f64; 100]) {
    let mut increments = [0.0f64; 100];
    let mut total_overlap = 0i64;
    let length = model.length;

    for &(block_start, block_end) in blocks {
        for &(exon_start, exon_end, exon_offset) in &model.exon_offsets {
            let ov_start = block_start.max(exon_start);
            let ov_end = block_end.min(exon_end);
            if ov_end <= ov_start {
                continue;
            }
            let (tx_start, tx_end) = if model.strand == "-" {
                (
                    exon_offset + (exon_end - ov_end),
                    exon_offset + (exon_end - ov_start),
                )
            } else {
                (
                    exon_offset + (ov_start - exon_start),
                    exon_offset + (ov_end - exon_start),
                )
            };
            total_overlap += ov_end - ov_start;
            if tx_end > tx_start {
                let first_bin = ((tx_start * 100) / length).min(99) as usize;
                let last_bin = (((tx_end - 1) * 100) / length).min(99) as usize;
                for (bin_idx, inc) in increments[first_bin..=last_bin].iter_mut().enumerate() {
                    let (bin_start, bin_end) = model.bin_bounds[first_bin + bin_idx];
                    if bin_end <= bin_start {
                        continue;
                    }
                    let overlap = tx_end.min(bin_end) - tx_start.max(bin_start);
                    if overlap > 0 {
                        *inc += (overlap as f64) / ((bin_end - bin_start) as f64);
                    }
                }
            }
        }
    }

    (total_overlap, increments)
}

pub(crate) fn update_coverage_from_bins(
    chrom_bins: &FxHashMap<i64, Vec<usize>>,
    blocks_1based: &[(i64, i64)],
    models: &[GeneModel],
    cov_arr: &mut [f64; 100],
) -> bool {
    if blocks_1based.is_empty() || models.is_empty() {
        return false;
    }
    let mut candidate_indices: FxHashSet<usize> = FxHashSet::default();
    for &(block_start, block_end) in blocks_1based {
        let first_bin = block_start.div_euclid(GENEBODY_BIN_SIZE);
        let last_bin = (block_end - 1).div_euclid(GENEBODY_BIN_SIZE);
        for bin_id in first_bin..=last_bin {
            if let Some(ids) = chrom_bins.get(&bin_id) {
                candidate_indices.extend(ids.iter().copied());
            }
        }
    }
    if candidate_indices.is_empty() {
        return false;
    }

    let mut ranked: Vec<(i64, &str, [f64; 100])> = Vec::new();
    for idx in candidate_indices {
        let model = &models[idx];
        let (overlap, increments) = project_blocks_to_gene_body(model, blocks_1based);
        if overlap > 0 {
            ranked.push((overlap, model.gene_id.as_str(), increments));
        }
    }
    if ranked.is_empty() {
        return false;
    }
    ranked.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(b.1)));
    if ranked.len() > 1 && ranked[0].0 == ranked[1].0 {
        return false;
    }

    for (dst, src) in cov_arr.iter_mut().zip(ranked[0].2.iter()) {
        *dst += *src;
    }
    true
}
