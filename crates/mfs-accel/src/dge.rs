use std::cmp::Ordering as CmpOrdering;
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::hash::{Hash, Hasher};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

use anyhow::{bail, Context, Result};
use clap::Args;
use flate2::write::GzEncoder;
use flate2::Compression;
use rayon::prelude::*;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{
    CompressionLevel, FetchDefinition, Header, IndexedReader, Read as BamRead, Record, Writer,
};
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

#[derive(Args, Debug, Clone)]
pub struct DgeArgs {
    /// JSON spec describing input BAM, reference barcodes/genes, and output paths
    #[arg(long)]
    pub spec: PathBuf,
}

#[derive(Debug, Deserialize)]
struct DgeSpec {
    input_bam: PathBuf,
    out_dir: PathBuf,
    project: String,
    barcodes: Vec<String>,
    genes: Vec<[String; 2]>,
    ham_dist: usize,
    count_introns: bool,
    collect_global_umis: bool,
    read_count_unit: String,
    out_ub_bam: Option<PathBuf>,
    #[serde(default = "default_samtools")]
    samtools_exec: String,
    tmp_root: Option<PathBuf>,
    #[serde(default = "default_threads")]
    threads: usize,
}

fn default_samtools() -> String {
    "samtools".to_string()
}

fn default_threads() -> usize {
    1
}

#[derive(Clone, Eq)]
enum UmiKey {
    Inline { len: u8, buf: [u8; 16] },
    Heap(Box<[u8]>),
}

impl UmiKey {
    fn from_bytes(bytes: &[u8]) -> Self {
        if bytes.len() <= 16 {
            let mut buf = [0u8; 16];
            buf[..bytes.len()].copy_from_slice(bytes);
            Self::Inline {
                len: bytes.len() as u8,
                buf,
            }
        } else {
            Self::Heap(bytes.to_vec().into_boxed_slice())
        }
    }

    fn as_slice(&self) -> &[u8] {
        match self {
            Self::Inline { len, buf } => &buf[..usize::from(*len)],
            Self::Heap(b) => b,
        }
    }
}

impl PartialEq for UmiKey {
    fn eq(&self, other: &Self) -> bool {
        self.as_slice() == other.as_slice()
    }
}

impl Hash for UmiKey {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.as_slice().hash(state);
    }
}

impl Ord for UmiKey {
    fn cmp(&self, other: &Self) -> CmpOrdering {
        self.as_slice().cmp(other.as_slice())
    }
}

impl PartialOrd for UmiKey {
    fn partial_cmp(&self, other: &Self) -> Option<CmpOrdering> {
        Some(self.cmp(other))
    }
}

type CorrectionMap = FxHashMap<usize, FxHashMap<usize, FxHashMap<UmiKey, UmiKey>>>;

#[derive(Default)]
struct ContigCounts {
    read_exon: FxHashMap<usize, FxHashMap<usize, u64>>,
    read_intron: FxHashMap<usize, FxHashMap<usize, u64>>,
    umi_exon: FxHashMap<usize, FxHashMap<usize, FxHashMap<UmiKey, u64>>>,
    umi_intron: FxHashMap<usize, FxHashMap<usize, FxHashMap<UmiKey, u64>>>,
    global_umis: FxHashMap<usize, FxHashMap<UmiKey, u64>>,
}

struct BarcodePass1Data {
    umi_exon: FxHashMap<usize, FxHashMap<UmiKey, u64>>,
    umi_intron: FxHashMap<usize, FxHashMap<UmiKey, u64>>,
    global_umis: FxHashMap<UmiKey, u64>,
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

#[derive(Debug, Serialize)]
struct CellSummaryEntry {
    umis: u64,
    genes: usize,
}

#[derive(Debug, Serialize)]
struct SplitSummary {
    exon: BTreeMap<String, CellSummaryEntry>,
    intron: BTreeMap<String, CellSummaryEntry>,
    inex: BTreeMap<String, CellSummaryEntry>,
}

#[derive(Debug, Serialize)]
struct CellMatrixStats {
    schema_version: u32,
    read_count_unit: String,
    umi: SplitSummary,
    read: SplitSummary,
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

fn aux_str<'a>(record: &'a Record, tag: &[u8; 2]) -> Option<&'a str> {
    match record.aux(tag) {
        Ok(Aux::String(val)) => Some(val),
        _ => None,
    }
}

fn write_json_atomic<T: Serialize>(path: &Path, payload: &T) -> Result<()> {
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

/// Deterministically map low-count UMI neighbors to higher-count parents,
/// matching `mfsflow/scripts/umi_utils.py::cluster_umis` semantics.
fn cluster_umis(counts: &FxHashMap<UmiKey, u64>, threshold: usize) -> FxHashMap<UmiKey, UmiKey> {
    let mut unique_umis: Vec<(&UmiKey, u64)> = counts.iter().map(|(u, &c)| (u, c)).collect();
    unique_umis.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(b.0)));

    let mut parent_map: FxHashMap<UmiKey, UmiKey> = FxHashMap::default();
    parent_map.reserve(unique_umis.len());
    for (u, _) in &unique_umis {
        parent_map.insert((*u).clone(), (*u).clone());
    }
    if threshold == 0 || unique_umis.is_empty() {
        return parent_map;
    }

    let umi_set: FxHashSet<&[u8]> = unique_umis.iter().map(|(u, _)| u.as_slice()).collect();
    let mut visited: FxHashSet<UmiKey> = FxHashSet::default();

    for (parent, _) in &unique_umis {
        if visited.contains(*parent) {
            continue;
        }
        let mut buf = (*parent).as_slice().to_vec();
        let mut neighbors = Vec::new();
        for dist in 1..=threshold {
            collect_hamming_neighbors(&mut buf, 0, dist, &umi_set, &visited, &mut neighbors);
        }
        for neighbor in neighbors {
            if neighbor != **parent && !visited.contains(&neighbor) {
                visited.insert(neighbor.clone());
                parent_map.insert(neighbor, (*parent).clone());
            }
        }
    }
    parent_map
}

fn collect_hamming_neighbors(
    buf: &mut Vec<u8>,
    start_pos: usize,
    remaining_dist: usize,
    umi_set: &FxHashSet<&[u8]>,
    visited: &FxHashSet<UmiKey>,
    out: &mut Vec<UmiKey>,
) {
    if remaining_dist == 0 {
        if umi_set.contains(buf.as_slice()) {
            let key = UmiKey::from_bytes(buf);
            if !visited.contains(&key) {
                out.push(key);
            }
        }
        return;
    }
    let len = buf.len();
    if start_pos + remaining_dist > len {
        return;
    }
    const BASES: [u8; 5] = *b"ACGTN";
    for pos in start_pos..=(len - remaining_dist) {
        let orig = buf[pos];
        for &b in &BASES {
            if b == orig {
                continue;
            }
            buf[pos] = b;
            collect_hamming_neighbors(buf, pos + 1, remaining_dist - 1, umi_set, visited, out);
        }
        buf[pos] = orig;
    }
}

fn balance_tid_chunks(tids_with_loads: &[(u32, u64)], max_workers: usize) -> Vec<Vec<u32>> {
    if tids_with_loads.is_empty() {
        return Vec::new();
    }
    let workers = max_workers.max(1).min(tids_with_loads.len());
    let mut sorted: Vec<(u32, u64, usize)> = tids_with_loads
        .iter()
        .enumerate()
        .map(|(idx, &(tid, load))| (tid, load, idx))
        .collect();
    sorted.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.2.cmp(&b.2)));

    let mut chunks: Vec<Vec<u32>> = vec![Vec::new(); workers];
    let mut loads: Vec<u64> = vec![0; workers];
    for (tid, load, _) in sorted {
        let target = (0..workers)
            .min_by_key(|&i| (loads[i], chunks[i].len(), i))
            .unwrap_or(0);
        chunks[target].push(tid);
        loads[target] += load;
    }
    chunks.into_iter().filter(|c| !c.is_empty()).collect()
}

fn partition_contiguous_tids(tids_with_loads: &[(u32, u64)], max_workers: usize) -> Vec<Vec<u32>> {
    if tids_with_loads.is_empty() {
        return Vec::new();
    }
    let workers = max_workers.max(1).min(tids_with_loads.len());
    if workers == 1 {
        return vec![tids_with_loads.iter().map(|&(tid, _)| tid).collect()];
    }
    let weights: Vec<u64> = tids_with_loads
        .iter()
        .map(|&(_, load)| load.max(1))
        .collect();
    let total_weight: u64 = weights.iter().sum();
    let mut remaining_weight = total_weight;
    let mut target_per_slice = (total_weight as f64) / (workers as f64);

    let mut slices = Vec::with_capacity(workers);
    let mut current_slice = Vec::new();
    let mut current_weight = 0u64;

    for (idx, (&(tid, _), &weight)) in tids_with_loads.iter().zip(weights.iter()).enumerate() {
        current_slice.push(tid);
        current_weight += weight;
        remaining_weight -= weight;
        let remaining_refs = tids_with_loads.len() - idx - 1;
        let remaining_slices = workers - slices.len() - 1;
        if remaining_slices > 0
            && remaining_refs >= remaining_slices
            && ((current_weight as f64) >= target_per_slice || remaining_refs == remaining_slices)
        {
            slices.push(current_slice);
            current_slice = Vec::new();
            current_weight = 0;
            target_per_slice = (remaining_weight as f64) / (remaining_slices as f64);
        }
    }
    if !current_slice.is_empty() {
        slices.push(current_slice);
    }
    slices
}

fn write_sparse_matrix(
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

fn summarize_exon_intron(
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
                    Some(String::from_utf8_lossy(parent.as_slice()).into_owned()),
                    true,
                );
            }
            return (Some(raw_umi.to_string()), true);
        }
    }
    (Some(raw_umi.to_string()), false)
}

static SLICE_RUN_SEQ: AtomicU64 = AtomicU64::new(0);

fn unique_run_token() -> String {
    let pid = std::process::id();
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let seq = SLICE_RUN_SEQ.fetch_add(1, Ordering::Relaxed);
    format!("{pid}.{nanos}.{seq}")
}

fn build_ub_slice_paths(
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
fn write_ub_bam_parallel(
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

pub fn run(args: DgeArgs) -> Result<()> {
    let spec_text = fs::read_to_string(&args.spec)
        .with_context(|| format!("Failed to read DGE spec {}", args.spec.display()))?;
    let spec: DgeSpec = serde_json::from_str(&spec_text)
        .with_context(|| format!("Failed to parse DGE spec {}", args.spec.display()))?;

    let threads = spec.threads.max(1);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .context("Failed to create rayon thread pool")?;

    let bc_to_idx: FxHashMap<String, usize> = spec
        .barcodes
        .iter()
        .enumerate()
        .map(|(i, bc)| (bc.clone(), i))
        .collect();
    let gene_to_idx: FxHashMap<String, usize> = spec
        .genes
        .iter()
        .enumerate()
        .map(|(i, g)| (g[0].clone(), i))
        .collect();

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
                            let umi_key =
                                aux_str(&record, b"UR").map(|s| UmiKey::from_bytes(s.as_bytes()));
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

                            if let Some(umi_str) = aux_str(&record, b"UR") {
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

    let need_correction_map = spec.ham_dist > 0 && spec.out_ub_bam.is_some();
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

                    let mapping = cluster_umis(&total_umis, spec.ham_dist);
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

                    if spec.collect_global_umis {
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
                if spec.collect_global_umis && !data.global_umis.is_empty() {
                    let mapping = cluster_umis(&data.global_umis, spec.ham_dist);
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
        if spec.collect_global_umis {
            for val in item.global_dist {
                *global_umi_freq.entry(val.to_string()).or_insert(0) += 1;
            }
            for val in item.gene_dist {
                *gene_umi_freq.entry(val.to_string()).or_insert(0) += 1;
            }
        }
    }

    let stats_root = spec.out_dir.join("stats");
    if spec.collect_global_umis {
        write_json_atomic(
            &stats_root.join(format!("{}.saturation_dist.json", spec.project)),
            &global_umi_freq,
        )?;
        write_json_atomic(
            &stats_root.join(format!("{}.gene_saturation_dist.json", spec.project)),
            &gene_umi_freq,
        )?;
    }

    let expression_root = spec.out_dir.join("expression");
    type MatrixCountTable = FxHashMap<usize, FxHashMap<usize, u64>>;
    let mut matrix_jobs: Vec<(&MatrixCountTable, String)> = vec![
        (&umi_exon_counts, format!("{}.exon.umi", spec.project)),
        (&read_exon, format!("{}.exon.read", spec.project)),
    ];
    if spec.count_introns {
        matrix_jobs.push((&umi_intron_counts, format!("{}.intron.umi", spec.project)));
        matrix_jobs.push((&umi_inex_counts, format!("{}.inex.umi", spec.project)));
        matrix_jobs.push((&read_intron, format!("{}.intron.read", spec.project)));
        matrix_jobs.push((&read_inex, format!("{}.inex.read", spec.project)));
    }
    pool.install(|| {
        matrix_jobs
            .par_iter()
            .try_for_each(|(counts, subdir_name)| {
                write_sparse_matrix(
                    counts,
                    &spec.genes,
                    &spec.barcodes,
                    &expression_root,
                    subdir_name,
                )
            })
    })?;

    let cell_stats = CellMatrixStats {
        schema_version: 1,
        read_count_unit: spec.read_count_unit,
        umi: summarize_exon_intron(&umi_exon_counts, &umi_intron_counts, &spec.barcodes),
        read: summarize_exon_intron(&read_exon, &read_intron, &spec.barcodes),
    };
    write_json_atomic(
        &stats_root.join(format!("{}.cell_matrix_stats.json", spec.project)),
        &cell_stats,
    )?;

    if let Some(ref out_ub) = spec.out_ub_bam {
        pool.install(|| {
            write_ub_bam_parallel(
                &spec.input_bam,
                out_ub,
                &tids_with_loads,
                &bc_to_idx,
                &gene_to_idx,
                &correction_map,
                spec.ham_dist,
                &spec.samtools_exec,
                spec.tmp_root.as_deref(),
                threads,
            )
        })?;
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cluster_umis_handles_n_and_deterministic_order() {
        let mut counts = FxHashMap::default();
        counts.insert(UmiKey::from_bytes(b"ACGT"), 10);
        counts.insert(UmiKey::from_bytes(b"ACGN"), 2);
        counts.insert(UmiKey::from_bytes(b"TTTT"), 5);
        let mapping = cluster_umis(&counts, 1);
        assert_eq!(mapping[&UmiKey::from_bytes(b"ACGN")].as_slice(), b"ACGT");
        assert_eq!(mapping[&UmiKey::from_bytes(b"TTTT")].as_slice(), b"TTTT");
    }

    #[test]
    fn test_partition_contiguous_references_preserves_order() {
        let tids = vec![(0, 500), (1, 500), (2, 100), (3, 100), (4, 100)];
        let slices = partition_contiguous_tids(&tids, 3);
        let flattened: Vec<u32> = slices.iter().flatten().copied().collect();
        assert_eq!(flattened, vec![0, 1, 2, 3, 4]);
        assert_eq!(slices.len(), 3);
    }

    #[test]
    fn test_build_ub_slice_paths_isolates_concurrent_same_sample_jobs() {
        let tmp_root =
            std::env::temp_dir().join(format!("mfs_dge_slice_iso_{}", unique_run_token()));
        fs::create_dir_all(&tmp_root).unwrap();

        let out_a = Path::new("/out_a/sample.ub.bam");
        let out_b = Path::new("/out_b/sample.ub.bam");

        let (dir_a, slices_a, token_a) = build_ub_slice_paths(&tmp_root, out_a, 2);
        let (dir_b, slices_b, token_b) = build_ub_slice_paths(&tmp_root, out_b, 2);

        assert_ne!(token_a, token_b);
        assert_ne!(dir_a, dir_b);
        assert_ne!(slices_a, slices_b);

        fs::create_dir_all(&dir_a).unwrap();
        fs::create_dir_all(&dir_b).unwrap();
        for p in slices_a.iter().chain(slices_b.iter()) {
            fs::write(p, b"bam-slice").unwrap();
        }

        // Cleaning up job A must not remove job B's slices.
        fs::remove_dir_all(&dir_a).unwrap();
        for p in &slices_b {
            assert!(p.exists(), "expected {} to remain intact", p.display());
        }

        let _ = fs::remove_dir_all(&tmp_root);
    }
}
