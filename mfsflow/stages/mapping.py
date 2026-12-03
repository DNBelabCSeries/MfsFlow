"""
Mapping stage: STAR alignment of filtered and barcode-corrected BAM files.

This module handles the second stage of the pipeline, which aligns
UMI-tagged and internal-barcode-tagged BAM files to the reference
genome using STAR, producing aligned BAM files for downstream counting.
"""

import glob
import json
import os
import shutil

from mfsflow.fs_utils import remove_path
from mfsflow.logging_utils import log_info
from mfsflow.path_layout import stage_state_dir
from mfsflow.stages import FILTERING


def _clear_previous_mapping_outputs(runtime):
    """Remove STAR outputs without deleting Filtering inputs used for resume."""
    removed = 0
    for read_type in ("umi", "internal"):
        prefix = os.path.join(
            runtime.analysis_dir,
            f"{runtime.project}.filtered.tagged.{read_type}.",
        )
        legacy_input = prefix + "unmapped.bam"
        for path in glob.glob(prefix + "*"):
            if path in {legacy_input, legacy_input + ".bai"}:
                continue
            if os.path.isdir(path) and not os.path.islink(path):
                shutil.rmtree(path)
            else:
                os.unlink(path)
            removed += 1
    if removed:
        log_info(f"Removed {removed} stale Mapping artifact(s) before rerun.")

    performance_opts = (getattr(runtime, "config", None) or {}).get("performance_opts") or {}
    stream_val = performance_opts.get("stream_bc_correction")
    stream_enabled = (
        stream_val.strip().lower() in {"1", "true", "yes", "y", "on"}
        if isinstance(stream_val, str)
        else bool(stream_val)
    )
    if stream_enabled:
        unused_stats = os.path.join(
            runtime.analysis_dir, "stats", f"{runtime.project}.unused_bc_stats.json"
        )
        if os.path.isfile(unused_stats) or os.path.islink(unused_stats):
            os.unlink(unused_stats)
            log_info(f"Removed stale streaming Mapping artifact before rerun: {unused_stats}")


def _filtering_manifest_bams(runtime):
    """Return validated Filtering BAM paths, including an earlier tmp root."""
    manifest_path = os.path.join(stage_state_dir(runtime.out_dir), f"{FILTERING}.manifest.json")
    try:
        with open(manifest_path, "r", encoding="utf-8") as handle:
            payload = json.load(handle)
    except FileNotFoundError:
        return None
    paths = sorted(a["path"] for a in payload["artifacts"] if a["path"].endswith(".bam"))
    for path in paths:
        if not os.path.isfile(path):
            raise FileNotFoundError(f"Missing Filtering manifest BAM: {path}")
    return paths


def run_mapping_stage(runtime, run_stage_cmd, umi_chunks=None, int_chunks=None):
    """Execute the mapping stage of the pipeline.
    
    Args:
        runtime (PipelineRuntime): Pipeline runtime configuration.
        run_stage_cmd (callable): Function to run stage commands with timing.
        umi_chunks (list, optional): UMI BAM chunk paths.
        int_chunks (list, optional): Internal barcode BAM chunk paths.
    """
    project = runtime.project
    analysis_dir = runtime.analysis_dir
    tmp_merge_path = runtime.tmp_merge_path
    out_dir = runtime.out_dir
    python_exec = runtime.python_exec
    yaml_file = runtime.yaml_file
    resolve_script = runtime.resolve_script

    log_info("Starting Mapping Stage")
    manifest = _filtering_manifest_bams(runtime) if runtime.which_stage == "Mapping" else None

    def find_chunks(suffix):
        if manifest is not None:
            return [path for path in manifest if path.endswith(suffix)]
        return sorted(glob.glob(os.path.join(tmp_merge_path, f"{glob.escape(project)}*{suffix}")))

    def select_inputs(source, provided):
        chunks = [] if manifest is not None else list(provided or [])
        chunks = chunks or find_chunks(f".filtered.tagged.{source}.bam") or find_chunks(".raw.tagged.bam")
        if chunks:
            return chunks, ",".join(chunks)
        legacy = os.path.join(analysis_dir, f"{project}.filtered.tagged.{source}.unmapped.bam")
        if (manifest is None or legacy in manifest) and os.path.isfile(legacy):
            return [], legacy
        if source == "umi" and runtime.which_stage == "Mapping":
            raise FileNotFoundError("Could not find input BAMs for Mapping stage (UMI).")
        return [], ""

    umi_chunks, umi_arg = select_inputs("umi", umi_chunks)
    int_chunks, int_arg = select_inputs("internal", int_chunks)
    _clear_previous_mapping_outputs(runtime)

    map_cmd = [
        python_exec,
        resolve_script("mapping_analysis.py"),
        yaml_file,
        "--umi_bam",
        umi_arg,
        "--internal_bam",
        int_arg,
    ]
    expect_id_file = os.path.join(out_dir, "config", "expect_id_barcode.tsv")
    map_cmd.extend(["--expect_id_file", expect_id_file])
    run_stage_cmd(map_cmd, "mapping_analysis.py")
    return umi_chunks, int_chunks

def cleanup_mapping_inputs(umi_chunks=None, int_chunks=None):
    """Remove Filtering inputs only after Mapping has been marked successful."""
    for path in set((umi_chunks or []) + (int_chunks or [])):
        try:
            remove_path(path)
        except OSError as exc:
            log_info(f"Warning: could not remove Mapping input {path}: {exc}")
