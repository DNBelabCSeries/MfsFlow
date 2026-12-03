use std::fs;
use std::os::unix::io::AsRawFd;
use std::path::Path;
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
    let staged_out = out_dir.join(format!(".{base_name}.{token}.tmp.bam"));
    let sort_tmp_prefix = scratch_dir.join(format!(".{base_name}.{token}.sort"));

    let mut sort_child = if spec.sort_out_bam {
        let sort_threads = spec
            .bam_sort_threads
            .map_or(threads, |configured| configured.get().min(threads));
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
        let child = command
            .arg("-l")
            .arg("2")
            .arg("-T")
            .arg(&sort_tmp_prefix)
            .arg("-o")
            .arg(&staged_out)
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
            let mut w = Writer::from_path(&staged_out, header, rust_htslib::bam::Format::Bam)
                .with_context(|| format!("Failed to open output BAM {}", staged_out.display()))?;
            if threads > 1 {
                let _ = w.set_threads(threads);
            }
            let _ = w.set_compression_level(CompressionLevel::Level(2));
            w
        };

        let io_threads = if spec.sort_out_bam {
            (threads / 4).max(1)
        } else {
            threads.max(1)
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
            tagger.write_source(input, &mut writer, io_threads, coverage, profile_writeback)?;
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
        if let Err(err) = write_res {
            let _ = fs::remove_file(&staged_out);
            return Err(err);
        }
        if !status.success() {
            let _ = fs::remove_file(&staged_out);
            bail!("{} sort failed with status {status}", spec.samtools_exec);
        }
        eprintln!(
            "count-dge sort drain: {:.2}s",
            started.elapsed().as_secs_f64()
        );
    } else if let Err(err) = write_res {
        let _ = fs::remove_file(&staged_out);
        return Err(err);
    }

    fs::rename(&staged_out, out_bam)?;

    if spec.sort_out_bam {
        let started = Instant::now();
        let status = Command::new(&spec.samtools_exec)
            .arg("index")
            .arg("-@")
            .arg(threads.max(1).to_string())
            .arg(out_bam)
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

    Ok(())
}
