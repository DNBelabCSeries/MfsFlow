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
    let full_dir = expression_root.join(subdir_name);
    fs::create_dir_all(&full_dir)?;

    let mut nnz: usize = 0;
    for bc_idx in 0..barcodes.len() {
        if let Some(gmap) = counts.get(&bc_idx) {
            nnz += gmap.values().filter(|&&c| c > 0).count();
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
        let mut entries: Vec<(usize, u64)> = Vec::new();
        for col_idx in 0..barcodes.len() {
            if let Some(gmap) = counts.get(&col_idx) {
                entries.clear();
                entries.extend(
                    gmap.iter()
                        .filter(|&(_, &c)| c > 0)
                        .map(|(&g_idx, &c)| (g_idx, c)),
                );
                entries.sort_unstable_by_key(|&(g_idx, _)| g_idx);
                for &(row_idx, count) in &entries {
                    writeln!(gz, "{} {} {}", row_idx + 1, col_idx + 1, count)?;
                }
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
