use std::fs;
use std::os::unix::io::AsRawFd;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::Instant;

use anyhow::{bail, Context, Result};
use rust_htslib::bam::{CompressionLevel, Header, Writer};
use rustc_hash::FxHashMap;

use crate::dge::{unique_run_token, CorrectionMap};
use crate::fc_postprocess::{GeneBodyModels, IntronChromBins};

use super::pass1::Coverage;
use super::writeback::WritebackTagger;
use super::CountDgeSpec;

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
    let pipe_threads = if spec.sort_out_bam {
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
    let tag_workers = free_threads.saturating_sub(reader_cost + compression_cost);
    let tag_pool = (tag_workers > 1)
        .then(|| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(tag_workers)
                .build()
        })
        .transpose()?;
    eprintln!(
        "count-dge pass 2: {} tag worker(s), {reader_workers} input BGZF worker(s)",
        tag_workers.max(1)
    );
    let write_index = spec.sort_out_bam && sort_supports_write_index(&spec.samtools_exec);
    let mut sort_child = if spec.sort_out_bam {
        let mut command = Command::new(&spec.samtools_exec);
        command.args(["sort", "-@"]).arg(sort_threads.to_string());
        if let Some(memory_mb) = spec.bam_sort_memory_mb {
            command.arg("-m").arg(format!("{memory_mb}M"));
        }
        eprintln!(
            "count-dge BAM sort: -@ {sort_threads}, memory per sorting thread: {}",
            spec.bam_sort_memory_mb
                .map_or_else(|| "samtools default".to_owned(), |mb| format!("{mb} MiB"))
        );
        let mut sort_output = staged.bam.as_os_str().to_os_string();
        if write_index {
            command.arg("--write-index");
            // samtools defaults to CSI when the index name is omitted.
            sort_output.push("##idx##");
            sort_output.push(&staged.bai);
            eprintln!("count-dge BAM sort: writing BAI inline");
        } else {
            eprintln!("count-dge BAM sort: separate BAI indexing (samtools lacks --write-index)");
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

    let profile_writeback = std::env::var_os("MFSFLOW_PROFILE_BAM_WRITEBACK").as_deref()
        == Some(std::ffi::OsStr::new("1"));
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
                .with_context(|| format!("Failed to open output BAM {}", staged.bam.display()))?;
            if compression_workers > 0 {
                w.set_threads(compression_workers)?;
            }
            let _ = w.set_compression_level(CompressionLevel::Level(2));
            w
        };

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
        for (input, coverage) in spec.inputs.iter().zip(coverage) {
            tagger.write_source(
                input,
                &mut writer,
                reader_workers,
                tag_pool.as_ref(),
                coverage,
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
