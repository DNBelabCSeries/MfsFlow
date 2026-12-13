"""Run fused Rust Counting or the featureCounts fallback."""

import glob
import json
import os
import shutil
import subprocess

from mfsflow.counting_runtime import fused_thread_settings, resolve_fused_bam_sort
from mfsflow.fs_utils import remove_path
from mfsflow.logging_utils import log_info
from mfsflow.path_layout import expression_dir, stats_dir
from mfsflow.scripts.dge_analysis import _as_bool
from mfsflow.tool_runtime import resolve_mfs_accel


def _log_fused_bam_space(input_paths, out_dir, tmp_root, sorted_bam):
    try:
        size = sum(os.path.getsize(path) for path in input_paths if os.path.isfile(path))
        if not size:
            return
        # Tagged BAM size varies with compression and tags. Use the compressed
        # STAR BAM size as a rough estimate for each copy.
        paths = [(out_dir, "final BAM")]
        if sorted_bam:
            paths.append((tmp_root or out_dir, "sort spill"))
        by_device = {}
        for path, purpose in paths:
            device = os.stat(path).st_dev
            by_device.setdefault(device, (path, []))[1].append(purpose)
        gibibyte = 1 << 30
        for path, purposes in by_device.values():
            free = shutil.disk_usage(path).free
            estimate = size * len(purposes)
            label = " + ".join(purposes)
            prefix = "Warning: " if free < estimate else ""
            log_info(
                f"{prefix}Counting disk estimate for {label} at {path}: "
                f"{estimate / gibibyte:.1f} GiB from STAR BAM size, {free / gibibyte:.1f} GiB free."
            )
    except OSError as exc:
        log_info(f"Warning: Unable to estimate Counting disk space: {exc}")


def _clear_previous_counting_outputs(runtime):
    """Remove Counting and downstream outputs while preserving Mapping BAMs."""
    project = runtime.project
    analysis_dir = runtime.analysis_dir
    candidates = []
    candidates.extend(glob.glob(os.path.join(expression_dir(analysis_dir), f"{project}.*")))
    candidates.extend(glob.glob(os.path.join(analysis_dir, f"{project}.filtered.Aligned.GeneTagged*")))
    candidates.extend(
        path
        for path in glob.glob(os.path.join(analysis_dir, f"{project}.filtered.tagged.*.Aligned.out.bam.*"))
        if not path.endswith((".bai", ".csi"))
    )

    stats_root = stats_dir(analysis_dir)
    for suffix in (
        ".read_stats.json",
        ".saturation_dist.json",
        ".gene_saturation_dist.json",
        ".cell_matrix_stats.json",
        ".stats.tsv",
        ".saturation.tsv",
        ".geneBodyCoverage.txt",
        ".geneBodyCoverage.pdf",
        ".features.pdf",
    ):
        candidates.append(os.path.join(stats_root, project + suffix))

    removed = 0
    for path in dict.fromkeys(candidates):
        if os.path.isdir(path) and not os.path.islink(path):
            shutil.rmtree(path)
            removed += 1
        elif os.path.isfile(path) or os.path.islink(path):
            os.unlink(path)
            removed += 1
    if removed:
        log_info(f"Removed {removed} stale Counting/Summarising artifact(s) before rerun.")


def run_counting_stage(runtime, run_stage_cmd):
    """Execute the counting stage of the pipeline.
    
    Args:
        runtime (PipelineRuntime): Pipeline runtime configuration.
        run_stage_cmd (callable): Function to run stage commands with timing.
    """
    project = runtime.project
    analysis_dir = runtime.analysis_dir
    yaml_file = runtime.yaml_file
    python_exec = runtime.python_exec
    samtools = runtime.tools.samtools
    resolve_script = runtime.resolve_script
    config = runtime.config

    log_info("Starting Counting Stage")
    _clear_previous_counting_outputs(runtime)

    umi_aligned = os.path.join(analysis_dir, f"{project}.filtered.tagged.umi.Aligned.out.bam")
    int_aligned = os.path.join(analysis_dir, f"{project}.filtered.tagged.internal.Aligned.out.bam")

    perf_opts = config.get("performance_opts", {}) or {}
    fusion_enabled = _as_bool(perf_opts.get("fused_counting_dge"), default=True)
    strategy = str((config.get("counting_opts") or {}).get("featurecounts_strategy", "hybrid")).strip().lower()
    if fusion_enabled and strategy == "hybrid" and all(
        _as_bool(perf_opts.get(option), default=True)
        for option in ("use_rust_fc_postprocess", "use_rust_dge")
    ):
        accelerator = resolve_mfs_accel(config)
        if accelerator:
            try:
                probe = subprocess.run(
                    [accelerator, "count-dge", "--help"], capture_output=True, text=True, timeout=10,
                )
            except (OSError, subprocess.TimeoutExpired) as exc:
                log_info(f"Unable to probe Rust Counting accelerator: {exc}")
            else:
                if probe.returncode == 0 and "reference_dictionary_validation" in probe.stdout:
                    sorted_bam = _as_bool(config.get("make_sorted_bam"))
                    if (sorted_bam and "sort_space_check" not in probe.stdout) or (
                        not sorted_bam and _as_bool(config.get("make_ub_bam"))
                    ):
                        _log_fused_bam_space(
                            (umi_aligned, int_aligned), analysis_dir, perf_opts.get("tmp_root"), sorted_bam,
                        )
                    settings = fused_thread_settings(perf_opts, config.get("num_threads", 4), sorted_bam)
                    memory_record = os.path.join(analysis_dir, "logs", f"{project}.bam_sort_memory.json")
                    if sorted_bam and "auto_sort_limit_mb" in probe.stdout:
                        remove_path(memory_record)
                    run_stage_cmd(
                        [
                            python_exec, resolve_script("run_fused_count_dge.py"), yaml_file,
                            "--umi_bam", umi_aligned, "--internal_bam", int_aligned,
                            "--accelerator", accelerator,
                        ],
                        "Fused Counting + DGE (Rust)",
                    )
                    execution = {
                        "backend": "rust_count_dge",
                        "strategy": strategy,
                        "accelerator": accelerator,
                        "counting_threads": settings["threads"],
                        "writeback_profile": (sorted_bam or _as_bool(config.get("make_ub_bam")))
                        and getattr(runtime, "exec_env", {}).get("MFSFLOW_PROFILE_BAM_WRITEBACK") == "1",
                    }
                    if sorted_bam:
                        execution["bam_sort"] = resolve_fused_bam_sort(
                            settings, probe.stdout, getattr(runtime, "exec_env", None),
                        )
                        if "auto_sort_limit_mb" in probe.stdout and os.path.isfile(memory_record):
                            with open(memory_record) as handle:
                                execution["bam_sort"]["memory_mb_per_thread"] = json.load(handle)
                    return execution
        log_info("Compatible Rust count-dge unavailable. Using the featureCounts path.")

    matrix_only = (
        fusion_enabled
        and not _as_bool(config.get("make_sorted_bam"))
        and not _as_bool(config.get("make_ub_bam"))
    )
    featurecounts_cmd = [
        python_exec, resolve_script("run_featurecounts.py"), yaml_file,
        "--umi_bam", umi_aligned, "--internal_bam", int_aligned,
    ]
    if matrix_only:
        featurecounts_cmd.append("--matrix-only")
        run_stage_cmd(featurecounts_cmd, "FeatureCounts + DGE (matrix only)")
    else:
        run_stage_cmd(featurecounts_cmd, "FeatureCounts (Python)")
        log_info("Starting DGE Analysis (Python)")
        dge_cmd = [python_exec, resolve_script("dge_analysis.py"), yaml_file, samtools]
        run_stage_cmd(dge_cmd, "dge_analysis.py")

    gene_tagged_bam = os.path.join(analysis_dir, f"{project}.filtered.Aligned.GeneTagged.bam")
    stats_enabled = str(config.get("make_stats", "yes")).lower() in ["yes", "true"]
    if not stats_enabled:
        remove_path(gene_tagged_bam)
    return {
        "backend": "featurecounts_matrix_only" if matrix_only else "featurecounts_dge",
        "strategy": strategy,
    }


def cleanup_counting_inputs(runtime):
    """Remove Mapping BAMs only after Counting has been marked successful."""
    project = runtime.project
    for suffix in (
        ".filtered.tagged.umi.Aligned.out.bam",
        ".filtered.tagged.internal.Aligned.out.bam",
        ".filtered.tagged.umi.Aligned.toTranscriptome.out.bam",
        ".filtered.tagged.internal.Aligned.toTranscriptome.out.bam",
    ):
        path = os.path.join(runtime.analysis_dir, project + suffix)
        try:
            remove_path(path)
        except OSError as exc:
            log_info(f"Warning: could not remove Counting input {path}: {exc}")
