use std::collections::HashMap;
use std::fs::{self, File, OpenOptions};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use anyhow::{Context, Result};
use flate2::write::GzEncoder;
use flate2::Compression;

fn temporary_output_path(path: &Path) -> PathBuf {
    let name = path
        .file_name()
        .and_then(|value| value.to_str())
        .unwrap_or("output");
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|value| value.as_nanos())
        .unwrap_or_default();
    path.with_file_name(format!(".{}.tmp-{}-{}", name, std::process::id(), nonce))
}

fn write_gzip_atomically<F>(path: &Path, write_contents: F) -> Result<()>
where
    F: FnOnce(&mut GzEncoder<BufWriter<File>>) -> std::io::Result<()>,
{
    let temporary = temporary_output_path(path);
    let result = (|| {
        let file = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&temporary)
            .with_context(|| format!("Creating temporary output: {:?}", temporary))?;
        let mut encoder = GzEncoder::new(BufWriter::new(file), Compression::default());
        write_contents(&mut encoder).with_context(|| format!("Writing {:?}", path))?;
        encoder
            .finish()
            .with_context(|| format!("Finishing gzip output: {:?}", path))?;
        fs::rename(&temporary, path)
            .with_context(|| format!("Replacing output atomically: {:?}", path))?;
        Ok(())
    })();

    if result.is_err() {
        let _ = fs::remove_file(&temporary);
    }
    result
}

use super::IsoformQuantifier;

impl IsoformQuantifier {
    /// Export a standard 10x-compatible MEX directory.
    ///
    /// Matrix Market uses integer values, so this export intentionally contains
    /// only molecules with a unique transcript assignment. Ambiguous molecules
    /// remain available through `fractional_counts` and `export_counts_tsv`.
    pub fn export_mex<P: AsRef<Path>>(&self, out_dir: P) -> Result<()> {
        let dir = out_dir.as_ref();
        fs::create_dir_all(dir).with_context(|| format!("Creating MEX directory: {:?}", dir))?;

        let barcodes_path = dir.join("barcodes.tsv.gz");
        let features_path = dir.join("features.tsv.gz");
        let matrix_path = dir.join("matrix.mtx.gz");

        // 1. Write barcodes.tsv.gz
        let cell_list: Vec<&String> = self.cells.iter().collect();
        let mut cell_to_idx: HashMap<&String, usize> = HashMap::with_capacity(cell_list.len());
        {
            for (idx, cell) in cell_list.iter().enumerate() {
                cell_to_idx.insert(cell, idx + 1); // 1-based index
            }
            write_gzip_atomically(&barcodes_path, |gz| {
                for cell in &cell_list {
                    writeln!(gz, "{}", cell)?;
                }
                Ok(())
            })?;
        }

        // 2. Write features.tsv.gz
        let tx_list: Vec<&String> = self.transcripts.iter().collect();
        let mut tx_to_idx: HashMap<&String, usize> = HashMap::with_capacity(tx_list.len());
        {
            for (idx, tx) in tx_list.iter().enumerate() {
                tx_to_idx.insert(tx, idx + 1); // 1-based index
            }
            write_gzip_atomically(&features_path, |gz| {
                for tx in &tx_list {
                    let gene = self
                        .transcript_to_gene
                        .get(*tx)
                        .map(|s| s.as_str())
                        .unwrap_or("Unknown");
                    // 10x format: <feature_id>\t<feature_name>\t<feature_type>
                    writeln!(gz, "{}\t{}\tGene Expression", tx, gene)?;
                }
                Ok(())
            })?;
        }

        // 3. Write matrix.mtx.gz (using unique molecule counts)
        {
            // Collect and sort coordinate entries by (feature_idx, barcode_idx)
            let mut entries: Vec<(usize, usize, u32)> =
                Vec::with_capacity(self.unique_counts.len());
            for ((tx, cell), count) in &self.unique_counts {
                if *count > 0 {
                    if let (Some(&f_idx), Some(&b_idx)) = (tx_to_idx.get(tx), cell_to_idx.get(cell))
                    {
                        entries.push((f_idx, b_idx, *count));
                    }
                }
            }
            entries.sort_unstable_by_key(|e| (e.0, e.1));

            write_gzip_atomically(&matrix_path, |gz| {
                writeln!(gz, "%%MatrixMarket matrix coordinate integer general")?;
                writeln!(
                    gz,
                    "%metadata_json: {{\"software_version\": \"mfs-stitcher-{}\"}}",
                    env!("CARGO_PKG_VERSION")
                )?;
                writeln!(
                    gz,
                    "{} {} {}",
                    tx_list.len(),
                    cell_list.len(),
                    entries.len()
                )?;

                for (f_idx, b_idx, count) in entries {
                    writeln!(gz, "{} {} {}", f_idx, b_idx, count)?;
                }
                Ok(())
            })?;
        }

        println!(
            "Exported 10x-compatible MEX matrix to {:?} ({} transcripts x {} cells)",
            dir,
            tx_list.len(),
            cell_list.len()
        );

        Ok(())
    }

    /// Export isoform counts summary TSV (gzipped)
    pub fn export_counts_tsv<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        let path_ref = path.as_ref();
        if let Some(parent) = path_ref.parent() {
            fs::create_dir_all(parent)?;
        }

        // Sort borrowed keys instead of copying every row into a BTreeMap.
        // The values remain in the existing hash maps, which keeps the peak
        // memory proportional to the number of output rows with less node
        // allocation overhead.
        let mut rows: Vec<(&(String, String), &f64)> = self.fractional_counts.iter().collect();
        rows.sort_unstable_by(|(left, _), (right, _)| {
            left.1.cmp(&right.1).then_with(|| left.0.cmp(&right.0))
        });

        write_gzip_atomically(path_ref, |gz| {
            writeln!(
                gz,
                "cell\tgene_id\ttranscript_id\tunique_counts\tfractional_counts\ttotal_reads"
            )?;

            for (key, frac) in rows {
                let tx = &key.0;
                let cell = &key.1;
                let uniq = self.unique_counts.get(key).copied().unwrap_or(0);
                let reads = self.read_counts.get(key).copied().unwrap_or(0);
                let gene = self
                    .transcript_to_gene
                    .get(tx)
                    .map(|s| s.as_str())
                    .unwrap_or("Unknown");
                writeln!(
                    gz,
                    "{}\t{}\t{}\t{}\t{:.6}\t{}",
                    cell, gene, tx, uniq, frac, reads
                )?;
            }
            Ok(())
        })?;
        println!("Exported isoform counts TSV to {:?}", path_ref);
        Ok(())
    }

    /// Export molecule-level audit detail TSV (gzipped)
    pub fn export_molecules_tsv<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        let path_ref = path.as_ref();
        if let Some(parent) = path_ref.parent() {
            fs::create_dir_all(parent)?;
        }

        write_gzip_atomically(path_ref, |gz| {
            writeln!(
                gz,
                "cell\tgene_id\tumi\ttranscripts\tn_transcripts\treads\tis_unique"
            )?;

            for mol in &self.molecules {
                let (tx_str, n_tx, is_uniq) = match &mol.transcripts {
                    Some(list) if !list.is_empty() => {
                        let s = list.join(",");
                        let n = list.len();
                        let u = if n == 1 { "1" } else { "0" };
                        (s, n, u)
                    }
                    _ => ("Unassigned".to_string(), 0, "0"),
                };

                writeln!(
                    gz,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    mol.cell, mol.gene, mol.umi, tx_str, n_tx, mol.reads, is_uniq
                )?;
            }
            Ok(())
        })?;
        println!("Exported molecule detail TSV to {:?}", path_ref);
        Ok(())
    }
}
