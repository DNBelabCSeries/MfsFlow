use std::fs;
use std::os::unix::io::AsRawFd;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::Instant;

use anyhow::{bail, Context, Result};
use rust_htslib::bam::{CompressionLevel, Header, HeaderView, Record, Writer};
use rustc_hash::FxHashMap;

use crate::dge::{unique_run_token, CorrectionMap};
use crate::fc_postprocess::{GeneBodyModels, IntronChromBins};

use super::pass1::Coverage;
use super::writeback::{BamRecordSink, WritebackTagger};
use super::CountDgeSpec;

const MAX_MAPPED_BUCKETS: usize = 24;

fn bai_path(bam: &Path) -> PathBuf {
    let mut path = bam.as_os_str().to_os_string();
    path.push(".bai");
    PathBuf::from(path)
}

struct StagedBam {
    bam: PathBuf,
    bai: PathBuf,
}

impl Drop for StagedBam {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.bam);
        let _ = fs::remove_file(&self.bai);
    }
}

struct TempDirGuard(PathBuf);

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

pub(super) fn build_tid_to_bucket(header: &Header) -> (Vec<usize>, usize) {
    let view = HeaderView::from_header(header);
    let n_targets = view.target_count() as usize;
    if n_targets == 0 {
        return (Vec::new(), 0);
    }
    let lengths: Vec<u64> = (0..n_targets)
        .map(|tid| view.target_len(tid as u32).unwrap_or(1).max(1))
        .collect();
    let num_buckets = n_targets.min(MAX_MAPPED_BUCKETS);
    let total_weight: u64 = lengths.iter().sum();
    let mut remaining_weight = total_weight;
    let mut target_per_bucket = (total_weight as f64) / (num_buckets as f64);

    let mut tid_to_bucket = vec![0usize; n_targets];
    let mut bucket_idx = 0usize;
    let mut current_weight = 0u64;

    for (tid, &weight) in lengths.iter().enumerate() {
        tid_to_bucket[tid] = bucket_idx;
        current_weight += weight;
        remaining_weight -= weight;
        let remaining_tids = n_targets - tid - 1;
        let remaining_buckets = num_buckets - bucket_idx - 1;
        if remaining_buckets > 0
            && remaining_tids >= remaining_buckets
            && ((current_weight as f64) >= target_per_bucket || remaining_tids == remaining_buckets)
        {
            bucket_idx += 1;
            current_weight = 0;
            target_per_bucket = (remaining_weight as f64) / (remaining_buckets as f64);
        }
    }
    (tid_to_bucket, bucket_idx + 1)
}

pub(super) struct BucketedBamWriter {
    bucket_dir: PathBuf,
    header: Header,
    tid_to_bucket: Vec<usize>,
    unmapped_bucket_idx: usize,
    writers: Vec<Option<Writer>>,
    paths: Vec<PathBuf>,
    counts: Vec<u64>,
}

impl BucketedBamWriter {
    pub(super) fn new(
        bucket_dir: PathBuf,
        header: Header,
        tid_to_bucket: Vec<usize>,
        num_mapped: usize,
    ) -> Self {
        let total = num_mapped + 1;
        let paths = (0..total)
            .map(|idx| bucket_dir.join(format!("bucket_{idx:03}.raw.bam")))
            .collect();
        let writers = (0..total).map(|_| None).collect();
        let counts = vec![0u64; total];
        Self {
            bucket_dir,
            header,
            tid_to_bucket,
            unmapped_bucket_idx: num_mapped,
            writers,
            paths,
            counts,
        }
    }

    pub(super) fn finish(self) -> Vec<(usize, PathBuf, u64)> {
        drop(self.writers);
        self.paths
            .into_iter()
            .zip(self.counts)
            .enumerate()
            .filter_map(|(idx, (path, count))| (count > 0).then_some((idx, path, count)))
            .collect()
    }
}

impl BamRecordSink for BucketedBamWriter {
    fn write_record(&mut self, record: &Record) -> Result<()> {
        let tid = record.tid();
        let idx = if tid >= 0 && (tid as usize) < self.tid_to_bucket.len() {
            self.tid_to_bucket[tid as usize]
        } else {
            self.unmapped_bucket_idx
        };
        if self.writers[idx].is_none() {
            fs::create_dir_all(&self.bucket_dir)?;
            let mut w = Writer::from_path(
                &self.paths[idx],
                &self.header,
                rust_htslib::bam::Format::Bam,
            )
            .with_context(|| format!("Failed to open bucket BAM {}", self.paths[idx].display()))?;
            let level = if idx == self.unmapped_bucket_idx {
                CompressionLevel::Level(2)
            } else {
                CompressionLevel::Level(1)
            };
            w.set_compression_level(level)?;
            self.writers[idx] = Some(w);
        }
        self.counts[idx] += 1;
        self.writers[idx].as_mut().unwrap().write(record)?;
        Ok(())
    }
}

fn move_or_copy_file(src: &Path, dst: &Path) -> Result<()> {
    if fs::rename(src, dst).is_ok() {
        return Ok(());
    }
    fs::copy(src, dst).with_context(|| {
        format!(
            "Failed to copy sorted BAM from {} to {}",
            src.display(),
            dst.display()
        )
    })?;
    let _ = fs::remove_file(src);
    Ok(())
}

fn run_samtools_sort_file(
    samtools_exec: &str,
    sort_threads: usize,
    memory_mb: Option<std::num::NonZeroUsize>,
    tmp_prefix: &Path,
    input_bam: &Path,
    output_bam: &Path,
) -> Result<()> {
    let mut command = Command::new(samtools_exec);
    command.args(["sort", "-@"]).arg(sort_threads.to_string());
    if let Some(mb) = memory_mb {
        command.arg("-m").arg(format!("{mb}M"));
    }
    let status = command
        .arg("-l")
        .arg("2")
        .arg("-T")
        .arg(tmp_prefix)
        .arg("-o")
        .arg(output_bam)
        .arg(input_bam)
        .status()
        .with_context(|| format!("Failed to execute {} sort", samtools_exec))?;
    if !status.success() {
        bail!("{} sort failed with status {status}", samtools_exec);
    }
    Ok(())
}

fn sort_supports_write_index(samtools: &str) -> bool {
    // Some samtools versions print sort help to stderr and exit nonzero.
    Command::new(samtools)
        .args(["sort", "--help"])
        .output()
        .is_ok_and(|help| {
            [&help.stdout, &help.stderr].iter().any(|stream| {
                String::from_utf8_lossy(stream)
                    .split_ascii_whitespace()
                    .any(|arg| arg == "--write-index")
            })
        })
}

#[allow(clippy::too_many_arguments)]
pub(super) fn write_final_tagged_bam(
    out_bam: &Path,
    spec: &CountDgeSpec,
    header: &Header,
    exon_by_tid: &[Option<IntronChromBins>],
    intron_by_tid: &[Option<IntronChromBins>],
    gene_map: &FxHashMap<String, String>,
    bc_to_idx: &FxHashMap<String, usize>,
    gene_to_idx: &FxHashMap<String, usize>,
    correction_map: &CorrectionMap,
    threads: usize,
    coverage: &mut [Coverage],
    cov_by_tid: &[Option<FxHashMap<i64, Vec<usize>>>],
    gene_models: &GeneBodyModels,
) -> Result<()> {
    let out_dir = out_bam.parent().unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(out_dir)?;
    let scratch_dir = spec.tmp_root.as_deref().unwrap_or(out_dir);
    fs::create_dir_all(scratch_dir)?;

    let token = unique_run_token();
    let base_name = out_bam
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("out");
    let staged_bam = out_dir.join(format!(".{base_name}.{token}.tmp.bam"));
    let staged = StagedBam {
        bai: bai_path(&staged_bam),
        bam: staged_bam,
    };
    let (tid_to_bucket, num_mapped) = build_tid_to_bucket(header);
    let plan = super::sort_space::plan(spec, tid_to_bucket.len(), scratch_dir, out_dir);
    let bucket_sort = plan.bucket;
    let scratch_dir = plan.scratch;
    let sort_tmp_prefix = scratch_dir.join(format!(".{base_name}.{token}.sort"));

    let sort_threads = if spec.sort_out_bam {
        // samtools -@ specifies threads in addition to its main thread.
        spec.bam_sort_threads.map_or_else(
            || (threads / 2).min(threads.saturating_sub(2)),
            |configured| configured.get().min(threads),
        )
    } else {
        0
    };
    let sort_memory = if let (Some(limit), Some(planned)) =
        (spec.auto_sort_limit_mb, spec.bam_sort_memory_mb)
    {
        let actual = sort_memory_budget(
            limit.get().saturating_sub(plan.reserve_mb),
            planned.get(),
            sort_threads.max(1),
        );
        if actual != planned.get() {
            eprintln!("count-dge: reducing automatic sort memory from {planned} to {actual} MiB per thread");
        }
        crate::dge::write_json_atomic(
            &spec
                .out_dir
                .join("logs")
                .join(format!("{}.bam_sort_memory.json", spec.project)),
            &actual,
        )?;
        std::num::NonZeroUsize::new(actual)
    } else {
        spec.bam_sort_memory_mb
    };

    let pipe_threads = if spec.sort_out_bam && !bucket_sort {
        sort_threads + 1
    } else {
        0
    };
    let free_threads = threads.saturating_sub(1 + pipe_threads);
    let reader_workers = (free_threads / 4).saturating_sub(1);
    let reader_cost = reader_workers + usize::from(reader_workers > 0);
    let compression_workers = if spec.sort_out_bam {
        0
    } else {
        (free_threads / 3).saturating_sub(1)
    };
    let compression_cost = compression_workers + usize::from(compression_workers > 0);
    let available = free_threads.saturating_sub(reader_cost + compression_cost);
    // Coordinator doubles as the sole tagger at low thread counts.
    let pipeline = available >= 2;
    let tag_workers = available.saturating_sub(2);
    let tag_pool = (tag_workers > 1)
        .then(|| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(tag_workers)
                .build()
        })
        .transpose()?;
    eprintln!(
        "count-dge pass 2: {} tag worker(s), {reader_workers} input BGZF worker(s), pipeline={pipeline}",
        tag_workers.max(1)
    );

    let profile_writeback = std::env::var_os("MFSFLOW_PROFILE_BAM_WRITEBACK").as_deref()
        == Some(std::ffi::OsStr::new("1"));
    let tagger = WritebackTagger {
        spec,
        exon_by_tid,
        intron_by_tid,
        gene_map,
        bc_to_idx,
        gene_to_idx,
        correction_map,
        cov_by_tid,
        gene_models,
    };

    let mut write_index = false;
    if bucket_sort {
        eprintln!(
            "count-dge BAM sort: -@ {sort_threads}, memory per sorting thread: {}",
            sort_memory.map_or_else(|| "samtools default".to_owned(), |mb| format!("{mb} MiB"))
        );
        eprintln!(
            "count-dge BAM sort: chromosome-bucketed mode ({num_mapped} mapped bucket(s) + unmapped)"
        );
        let bucket_dir = scratch_dir.join(format!(".{base_name}.{token}.buckets"));
        fs::create_dir_all(&bucket_dir)?;
        let _bucket_guard = TempDirGuard(bucket_dir.clone());

        let mut bucket_writer = BucketedBamWriter::new(
            bucket_dir.clone(),
            header.clone(),
            tid_to_bucket,
            num_mapped,
        );
        for (input, coverage) in spec.inputs.iter().zip(coverage) {
            tagger.write_source(
                input,
                &mut bucket_writer,
                reader_workers,
                tag_pool.as_ref(),
                coverage,
                pipeline,
                profile_writeback,
            )?;
        }
        let buckets = bucket_writer.finish();

        let sort_started = Instant::now();
        if buckets.is_empty() {
            let empty_raw = bucket_dir.join("empty.raw.bam");
            {
                let empty_writer =
                    Writer::from_path(&empty_raw, header, rust_htslib::bam::Format::Bam)?;
                drop(empty_writer);
            }
            run_samtools_sort_file(
                &spec.samtools_exec,
                sort_threads,
                sort_memory,
                &sort_tmp_prefix,
                &empty_raw,
                &staged.bam,
            )?;
        } else {
            let num_buckets = buckets.len();
            let mut ordered_sorted_paths = Vec::with_capacity(num_buckets);
            for (idx, raw_path, _count) in buckets {
                let sorted_path = bucket_dir.join(format!("bucket_{idx:03}.sorted.bam"));
                let bucket_tmp = bucket_dir.join(format!("bucket_{idx:03}.sort_tmp"));
                run_samtools_sort_file(
                    &spec.samtools_exec,
                    sort_threads,
                    sort_memory,
                    &bucket_tmp,
                    &raw_path,
                    &sorted_path,
                )?;
                let _ = fs::remove_file(&raw_path);
                ordered_sorted_paths.push(sorted_path);
            }

            if ordered_sorted_paths.len() == 1 {
                move_or_copy_file(&ordered_sorted_paths[0], &staged.bam)?;
            } else {
                let mut cmd = Command::new(&spec.samtools_exec);
                cmd.arg("cat").arg("-o").arg(&staged.bam);
                for path in &ordered_sorted_paths {
                    cmd.arg(path);
                }
                let status = cmd
                    .status()
                    .with_context(|| format!("Failed to execute {} cat", spec.samtools_exec))?;
                if !status.success() {
                    bail!("{} cat failed with status {status}", spec.samtools_exec);
                }
            }
        }
        eprintln!(
            "count-dge sort drain: {:.2}s",
            sort_started.elapsed().as_secs_f64()
        );
    } else {
        write_index = spec.sort_out_bam && sort_supports_write_index(&spec.samtools_exec);
        let mut sort_child = if spec.sort_out_bam {
            let mut command = Command::new(&spec.samtools_exec);
            command.args(["sort", "-@"]).arg(sort_threads.to_string());
            if let Some(memory_mb) = sort_memory {
                command.arg("-m").arg(format!("{memory_mb}M"));
            }
            eprintln!(
                "count-dge BAM sort: -@ {sort_threads}, memory per sorting thread: {}",
                sort_memory.map_or_else(|| "samtools default".to_owned(), |mb| format!("{mb} MiB"))
            );
            let mut sort_output = staged.bam.as_os_str().to_os_string();
            if write_index {
                command.arg("--write-index");
                // samtools defaults to CSI when the index name is omitted.
                sort_output.push("##idx##");
                sort_output.push(&staged.bai);
                eprintln!("count-dge BAM sort: writing BAI inline");
            } else {
                eprintln!(
                    "count-dge BAM sort: separate BAI indexing (samtools lacks --write-index)"
                );
            }
            let child = command
                .arg("-l")
                .arg("2")
                .arg("-T")
                .arg(&sort_tmp_prefix)
                .arg("-o")
                .arg(sort_output)
                .arg("-")
                .stdin(Stdio::piped())
                .spawn()
                .with_context(|| format!("Failed to spawn {} sort", spec.samtools_exec))?;
            Some(child)
        } else {
            None
        };

        let write_res: Result<()> = (|| {
            let mut writer = if let Some(ref child) = sort_child {
                let stdin = child
                    .stdin
                    .as_ref()
                    .context("samtools sort stdin pipe missing")?;
                let fd_path = format!("/dev/fd/{}", stdin.as_raw_fd());
                let mut w = Writer::from_path(&fd_path, header, rust_htslib::bam::Format::Bam)
                    .with_context(|| format!("Failed to open BAM pipe writer {fd_path}"))?;
                let _ = w.set_compression_level(CompressionLevel::Uncompressed);
                w
            } else {
                let mut w = Writer::from_path(&staged.bam, header, rust_htslib::bam::Format::Bam)
                    .with_context(|| {
                    format!("Failed to open output BAM {}", staged.bam.display())
                })?;
                if compression_workers > 0 {
                    w.set_threads(compression_workers)?;
                }
                let _ = w.set_compression_level(CompressionLevel::Level(2));
                w
            };

            for (input, coverage) in spec.inputs.iter().zip(coverage) {
                tagger.write_source(
                    input,
                    &mut writer,
                    reader_workers,
                    tag_pool.as_ref(),
                    coverage,
                    pipeline,
                    profile_writeback,
                )?;
            }
            drop(writer);
            Ok(())
        })();

        if let Some(mut child) = sort_child.take() {
            let started = Instant::now();
            drop(child.stdin.take());
            let status = child
                .wait()
                .with_context(|| format!("Failed waiting for {} sort", spec.samtools_exec))?;
            write_res?;
            if !status.success() {
                bail!("{} sort failed with status {status}", spec.samtools_exec);
            }
            eprintln!(
                "count-dge sort drain: {:.2}s",
                started.elapsed().as_secs_f64()
            );
        } else {
            write_res?;
        }
    }

    if spec.sort_out_bam && !write_index {
        let started = Instant::now();
        let status = Command::new(&spec.samtools_exec)
            .arg("index")
            .arg("-@")
            .arg(threads.max(1).to_string())
            .arg(&staged.bam)
            .arg(&staged.bai)
            .status()
            .with_context(|| format!("Failed to execute {} index", spec.samtools_exec))?;
        if !status.success() {
            bail!("{} index failed with status {status}", spec.samtools_exec);
        }
        eprintln!(
            "count-dge final BAM index: {:.2}s",
            started.elapsed().as_secs_f64()
        );
    }

    if spec.sort_out_bam {
        let index = fs::metadata(&staged.bai)
            .with_context(|| format!("Missing BAM index {}", staged.bai.display()))?;
        if !index.is_file() || index.len() == 0 {
            bail!("Empty or invalid BAM index {}", staged.bai.display());
        }
        let final_bai = bai_path(out_bam);
        fs::rename(&staged.bai, &final_bai)?;
        if let Err(err) = fs::rename(&staged.bam, out_bam) {
            let _ = fs::remove_file(&final_bai);
            return Err(err)
                .with_context(|| format!("Failed to publish BAM {}", out_bam.display()));
        }
    } else {
        fs::rename(&staged.bam, out_bam)?;
    }

    Ok(())
}

// Only lower the auto budget. Reserve a quarter of remaining memory for
// other processes, sort overhead, and the writeback queue.
fn sort_memory_budget(limit: usize, planned: usize, workers: usize) -> usize {
    let mib = |path: &str, key: &str| -> Option<usize> {
        let text = fs::read_to_string(path).ok()?;
        let value = text
            .lines()
            .find_map(|s| s.strip_prefix(key))?
            .split_whitespace()
            .next()?;
        Some(value.parse::<usize>().ok()? / 1024)
    };
    let rss = mib("/proc/self/status", "VmRSS:").unwrap_or(0);
    let available = mib("/proc/meminfo", "MemAvailable:").unwrap_or(limit);
    let room = limit.saturating_sub(rss).min(available);
    planned.min((room.saturating_mul(3) / 4 / workers).max(1))
}
