use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{
    CompressionLevel, FetchDefinition, Header, IndexedReader, Read as BamRead, Record, Writer,
};
use rustc_hash::FxHashMap;

use super::UmiKey;
use super::{aux_str, partition_contiguous_tids, CorrectionMap};

fn resolve_corrected_umi(
    record: &Record,
    bc_to_idx: &FxHashMap<String, usize>,
    gene_to_idx: &FxHashMap<String, usize>,
    correction_map: &CorrectionMap,
    ham_dist: usize,
) -> (Option<String>, bool) {
    let raw_umi = aux_str(record, b"UR").or_else(|| aux_str(record, b"UB"));
    let raw_umi = match raw_umi {
        Some(u) if !u.is_empty() => u,
        _ => return (None, false),
    };
    if ham_dist == 0 {
        return (Some(raw_umi.to_string()), true);
    }
    let bc = match aux_str(record, b"CB").and_then(|b| bc_to_idx.get(b)) {
        Some(&idx) => idx,
        None => return (Some(raw_umi.to_string()), false),
    };
    let gene = match aux_str(record, b"GX").and_then(|g| gene_to_idx.get(g)) {
        Some(&idx) => idx,
        None => return (Some(raw_umi.to_string()), false),
    };
    if let Some(bc_map) = correction_map.get(&bc) {
        if let Some(gene_map) = bc_map.get(&gene) {
            let key = UmiKey::from_bytes(raw_umi.as_bytes());
            if let Some(parent) = gene_map.get(&key) {
                return (
                    Some(String::from_utf8_lossy(&parent.to_bytes()).into_owned()),
                    true,
                );
            }
            return (Some(raw_umi.to_string()), true);
        }
    }
    (Some(raw_umi.to_string()), false)
}

static SLICE_RUN_SEQ: AtomicU64 = AtomicU64::new(0);

pub(crate) fn unique_run_token() -> String {
    let pid = std::process::id();
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let seq = SLICE_RUN_SEQ.fetch_add(1, Ordering::Relaxed);
    format!("{pid}.{nanos}.{seq}")
}

pub(super) fn build_ub_slice_paths(
    scratch_dir: &Path,
    out_bam: &Path,
    num_slices: usize,
) -> (PathBuf, Vec<PathBuf>, String) {
    let base_name = out_bam.file_name().and_then(|s| s.to_str()).unwrap_or("ub");
    let token = unique_run_token();
    let slice_dir = scratch_dir.join(format!(".{base_name}.ub_slices.{token}"));
    let chunk_paths = (0..num_slices)
        .map(|i| slice_dir.join(format!("slice_{i:03}.bam")))
        .collect();
    (slice_dir, chunk_paths, token)
}

#[allow(clippy::too_many_arguments)]
pub(super) fn write_ub_bam_parallel(
    input_bam: &Path,
    out_bam: &Path,
    tids_with_loads: &[(u32, u64)],
    bc_to_idx: &FxHashMap<String, usize>,
    gene_to_idx: &FxHashMap<String, usize>,
    correction_map: &CorrectionMap,
    ham_dist: usize,
    samtools_exec: &str,
    tmp_root: Option<&Path>,
    threads: usize,
) -> Result<()> {
    let slices = partition_contiguous_tids(tids_with_loads, threads.saturating_sub(1).max(1));
    enum SliceTarget {
        Contigs(Vec<u32>),
        Unmapped,
    }
    let mut targets: Vec<SliceTarget> = slices.into_iter().map(SliceTarget::Contigs).collect();
    targets.push(SliceTarget::Unmapped);

    let out_dir = out_bam.parent().unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(out_dir)?;
    let scratch_dir = tmp_root.unwrap_or(out_dir);
    fs::create_dir_all(scratch_dir)?;

    let io_threads = (threads / (2 * targets.len().max(1))).max(1);
    let (slice_dir, chunk_paths, run_token) =
        build_ub_slice_paths(scratch_dir, out_bam, targets.len());
    fs::create_dir_all(&slice_dir)?;

    let header = {
        let reader = IndexedReader::from_path(input_bam)?;
        Header::from_template(reader.header())
    };

    let write_res: Result<()> = targets.par_iter().zip(chunk_paths.par_iter()).try_for_each(
        |(target, chunk_path)| -> Result<()> {
            let mut reader = IndexedReader::from_path(input_bam)?;
            let _ = reader.set_threads(io_threads);
            let mut writer = Writer::from_path(chunk_path, &header, rust_htslib::bam::Format::Bam)?;
            let _ = writer.set_threads(io_threads);
            let _ = writer.set_compression_level(CompressionLevel::Level(2));

            let mut record = Record::new();
            let write_fetched = |reader: &mut IndexedReader,
                                 writer: &mut Writer,
                                 record: &mut Record|
             -> Result<()> {
                while let Some(res) = reader.read(record) {
                    res?;
                    let (final_umi, keep_ub) = resolve_corrected_umi(
                        record,
                        bc_to_idx,
                        gene_to_idx,
                        correction_map,
                        ham_dist,
                    );
                    if let Some(umi) = final_umi {
                        let _ = record.remove_aux(b"UB");
                        if keep_ub {
                            record.push_aux(b"UB", Aux::String(&umi))?;
                        }
                    }
                    writer.write(record)?;
                }
                Ok(())
            };

            match target {
                SliceTarget::Contigs(tids) => {
                    for &tid in tids {
                        reader.fetch(FetchDefinition::CompleteTid(tid as i32))?;
                        write_fetched(&mut reader, &mut writer, &mut record)?;
                    }
                }
                SliceTarget::Unmapped => {
                    reader.fetch(FetchDefinition::Unmapped)?;
                    write_fetched(&mut reader, &mut writer, &mut record)?;
                }
            }
            Ok(())
        },
    );

    if let Err(err) = write_res {
        let _ = fs::remove_dir_all(&slice_dir);
        return Err(err);
    }

    let staged_out = out_dir.join(format!(
        ".{}.{run_token}.tmp.bam",
        out_bam.file_name().and_then(|s| s.to_str()).unwrap_or("ub")
    ));
    let mut cmd = Command::new(samtools_exec);
    cmd.arg("cat").arg("-o").arg(&staged_out);
    for p in &chunk_paths {
        cmd.arg(p);
    }
    let status = cmd
        .status()
        .with_context(|| format!("Failed to execute {samtools_exec} cat"))?;
    let _ = fs::remove_dir_all(&slice_dir);
    if !status.success() {
        let _ = fs::remove_file(&staged_out);
        bail!("{samtools_exec} cat failed with status {status}");
    }
    fs::rename(&staged_out, out_bam)?;
    Ok(())
}
