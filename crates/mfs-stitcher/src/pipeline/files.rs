use std::fs;
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use anyhow::{bail, Context, Result};
use rust_htslib::bam;

pub(super) fn temporary_sibling(path: &Path, suffix: &str) -> PathBuf {
    let name = path
        .file_name()
        .and_then(|value| value.to_str())
        .unwrap_or("output");
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|value| value.as_nanos())
        .unwrap_or_default();
    path.with_file_name(format!(
        ".{}.{}-{}-{}",
        name,
        suffix,
        std::process::id(),
        nonce
    ))
}

pub(super) fn prepare_bam_output(input: &Path, output: &Path) -> Result<()> {
    if let Some(parent) = output.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .with_context(|| format!("Creating BAM output directory: {:?}", parent))?;
        }
    }

    let input_path = fs::canonicalize(input)
        .with_context(|| format!("Resolving input BAM path: {:?}", input))?;
    let output_path = if output.exists() {
        fs::canonicalize(output)
            .with_context(|| format!("Resolving output BAM path: {:?}", output))?
    } else {
        let parent = output
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let file_name = output
            .file_name()
            .context("BAM output path has no file name")?;
        fs::canonicalize(parent)
            .with_context(|| format!("Resolving BAM output directory: {:?}", parent))?
            .join(file_name)
    };

    if input_path == output_path {
        bail!("Input and output BAM paths must be different: {:?}", input);
    }
    Ok(())
}

pub(super) fn remove_path_if_present(path: &Path) {
    let _ = fs::remove_file(path);
}

pub(super) fn publish_bam(
    staging_bam: &Path,
    staging_bai: &Path,
    output_bam: &Path,
    written: usize,
    num_threads: usize,
) -> Result<()> {
    // Build the index before publishing the staged BAM.
    if written > 0 {
        println!("Building BAM index (.bai) for {:?}...", staging_bam);
        if let Err(error) = bam::index::build(
            staging_bam,
            Some(staging_bai),
            bam::index::Type::Bai,
            num_threads as u32,
        ) {
            remove_path_if_present(staging_bam);
            remove_path_if_present(staging_bai);
            return Err(error)
                .with_context(|| format!("Building BAI index for output BAM {:?}", output_bam));
        }
    }

    if let Err(error) = fs::rename(staging_bam, output_bam) {
        remove_path_if_present(staging_bam);
        remove_path_if_present(staging_bai);
        return Err(error).with_context(|| format!("Publishing output BAM {:?}", output_bam));
    }

    let final_bai = PathBuf::from(format!("{}.bai", output_bam.display()));
    let final_csi = PathBuf::from(format!("{}.csi", output_bam.display()));
    if written > 0 {
        if let Err(error) = fs::rename(staging_bai, &final_bai) {
            remove_path_if_present(staging_bai);
            return Err(error).with_context(|| format!("Publishing BAM index {:?}", final_bai));
        }
        remove_path_if_present(&final_csi);
        println!("Successfully created index {:?}", final_bai);
    } else {
        // Prevent a stale index from being paired with a newly written empty BAM.
        remove_path_if_present(staging_bai);
        remove_path_if_present(&final_bai);
        remove_path_if_present(&final_csi);
    }

    Ok(())
}
