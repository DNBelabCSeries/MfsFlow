use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::Result;
use flate2::write::GzEncoder;
use flate2::Compression;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Serialize;

use super::unique_run_token;

#[derive(Debug, Serialize)]
pub(crate) struct CellSummaryEntry {
    pub(crate) umis: u64,
    pub(crate) genes: usize,
}

#[derive(Debug, Serialize)]
pub(crate) struct SplitSummary {
    pub(crate) exon: BTreeMap<String, CellSummaryEntry>,
    pub(crate) intron: BTreeMap<String, CellSummaryEntry>,
    pub(crate) inex: BTreeMap<String, CellSummaryEntry>,
}

#[derive(Debug, Serialize)]
pub(crate) struct CellMatrixStats {
    pub(crate) schema_version: u32,
    pub(crate) read_count_unit: String,
    pub(crate) umi: SplitSummary,
    pub(crate) read: SplitSummary,
}

pub(crate) fn write_json_atomic<T: Serialize>(path: &Path, payload: &T) -> Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    let tmp_path = path.with_extension(format!("{}.tmp.json", unique_run_token()));
    {
        let file = File::create(&tmp_path)?;
        let mut bw = BufWriter::new(file);
        serde_json::to_writer(&mut bw, payload)?;
        bw.flush()?;
    }
    fs::rename(&tmp_path, path)?;
    Ok(())
}

pub(crate) fn write_sparse_matrix(
    counts: &FxHashMap<usize, FxHashMap<usize, u64>>,
    genes: &[[String; 2]],
    barcodes: &[String],
    expression_root: &Path,
    subdir_name: &str,
) -> Result<()> {
    write_sparse_matrix_with_additional(counts, None, genes, barcodes, expression_root, subdir_name)
}

pub(crate) fn write_sparse_matrix_with_additional(
    counts: &FxHashMap<usize, FxHashMap<usize, u64>>,
    additional_counts: Option<&FxHashMap<usize, FxHashMap<usize, u64>>>,
    genes: &[[String; 2]],
    barcodes: &[String],
    expression_root: &Path,
    subdir_name: &str,
) -> Result<()> {
    let full_dir = expression_root.join(subdir_name);
    fs::create_dir_all(&full_dir)?;

    let mut nnz: usize = 0;
    let mut entries: Vec<(usize, u64)> = Vec::new();
    for bc_idx in 0..barcodes.len() {
        if let Some(additional_counts) = additional_counts {
            let primary = counts.get(&bc_idx);
            nnz += primary
                .into_iter()
                .flat_map(|m| m.values())
                .filter(|&&n| n > 0)
                .count();
            if let Some(extra) = additional_counts.get(&bc_idx) {
                nnz += extra
                    .iter()
                    .filter(|&(gene, &n)| {
                        n > 0 && primary.and_then(|m| m.get(gene)).copied().unwrap_or(0) == 0
                    })
                    .count();
            }
        } else if let Some(gene_counts) = counts.get(&bc_idx) {
            nnz += gene_counts.values().filter(|&&count| count > 0).count();
        }
    }

    let matrix_final = full_dir.join("matrix.mtx.gz");
    let barcodes_final = full_dir.join("barcodes.tsv.gz");
    let features_final = full_dir.join("features.tsv.gz");

    let token = unique_run_token();
    let matrix_tmp = full_dir.join(format!(".matrix.mtx.gz.{token}.tmp"));
    let barcodes_tmp = full_dir.join(format!(".barcodes.tsv.gz.{token}.tmp"));
    let features_tmp = full_dir.join(format!(".features.tsv.gz.{token}.tmp"));

    {
        let mut gz = BufWriter::new(GzEncoder::new(
            File::create(&matrix_tmp)?,
            Compression::fast(),
        ));
        writeln!(gz, "%%MatrixMarket matrix coordinate integer general")?;
        writeln!(gz, "%")?;
        writeln!(gz, "{} {} {}", genes.len(), barcodes.len(), nnz)?;
        for col_idx in 0..barcodes.len() {
            collect_matrix_entries(counts, additional_counts, col_idx, &mut entries);
            for &(row_idx, count) in &entries {
                writeln!(gz, "{} {} {}", row_idx + 1, col_idx + 1, count)?;
            }
        }
        gz.into_inner()?.finish()?;
    }

    {
        let mut gz = BufWriter::new(GzEncoder::new(
            File::create(&barcodes_tmp)?,
            Compression::fast(),
        ));
        for bc in barcodes {
            writeln!(gz, "{bc}")?;
        }
        gz.into_inner()?.finish()?;
    }

    {
        let mut gz = BufWriter::new(GzEncoder::new(
            File::create(&features_tmp)?,
            Compression::fast(),
        ));
        for g in genes {
            writeln!(gz, "{}\t{}\tGene Expression", g[0], g[1])?;
        }
        gz.into_inner()?.finish()?;
    }

    fs::rename(&matrix_tmp, &matrix_final)?;
    fs::rename(&barcodes_tmp, &barcodes_final)?;
    fs::rename(&features_tmp, &features_final)?;
    Ok(())
}

fn collect_matrix_entries(
    counts: &FxHashMap<usize, FxHashMap<usize, u64>>,
    additional_counts: Option<&FxHashMap<usize, FxHashMap<usize, u64>>>,
    barcode_idx: usize,
    entries: &mut Vec<(usize, u64)>,
) {
    entries.clear();
    for source in [Some(counts), additional_counts].into_iter().flatten() {
        if let Some(gene_counts) = source.get(&barcode_idx) {
            entries.extend(
                gene_counts
                    .iter()
                    .filter(|&(_, &count)| count > 0)
                    .map(|(&gene_idx, &count)| (gene_idx, count)),
            );
        }
    }
    entries.sort_unstable_by_key(|&(gene_idx, _)| gene_idx);

    if additional_counts.is_none() {
        return;
    }
    let mut compacted = 0;
    for read_idx in 0..entries.len() {
        let (gene_idx, count) = entries[read_idx];
        if compacted > 0 && entries[compacted - 1].0 == gene_idx {
            entries[compacted - 1].1 += count;
        } else {
            entries[compacted] = (gene_idx, count);
            compacted += 1;
        }
    }
    entries.truncate(compacted);
}

pub(crate) fn summarize_exon_intron(
    exon_counts: &FxHashMap<usize, FxHashMap<usize, u64>>,
    intron_counts: &FxHashMap<usize, FxHashMap<usize, u64>>,
    barcodes: &[String],
) -> SplitSummary {
    let mut exon_summary = BTreeMap::new();
    let mut intron_summary = BTreeMap::new();
    let mut inex_summary = BTreeMap::new();

    for (bc_idx, bc_name) in barcodes.iter().enumerate() {
        let ex_map = exon_counts.get(&bc_idx);
        let in_map = intron_counts.get(&bc_idx);

        let mut ex_umis = 0u64;
        let mut ex_genes: FxHashSet<usize> = FxHashSet::default();
        if let Some(m) = ex_map {
            for (&g, &v) in m {
                if v > 0 {
                    ex_umis += v;
                    ex_genes.insert(g);
                }
            }
        }
        if !ex_genes.is_empty() {
            exon_summary.insert(
                bc_name.clone(),
                CellSummaryEntry {
                    umis: ex_umis,
                    genes: ex_genes.len(),
                },
            );
        }

        let mut in_umis = 0u64;
        let mut in_genes: FxHashSet<usize> = FxHashSet::default();
        if let Some(m) = in_map {
            for (&g, &v) in m {
                if v > 0 {
                    in_umis += v;
                    in_genes.insert(g);
                }
            }
        }
        if !in_genes.is_empty() {
            intron_summary.insert(
                bc_name.clone(),
                CellSummaryEntry {
                    umis: in_umis,
                    genes: in_genes.len(),
                },
            );
        }

        if !ex_genes.is_empty() || !in_genes.is_empty() {
            let union_len = ex_genes.union(&in_genes).count();
            inex_summary.insert(
                bc_name.clone(),
                CellSummaryEntry {
                    umis: ex_umis + in_umis,
                    genes: union_len,
                },
            );
        }
    }

    SplitSummary {
        exon: exon_summary,
        intron: intron_summary,
        inex: inex_summary,
    }
}
