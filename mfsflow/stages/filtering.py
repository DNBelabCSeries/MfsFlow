"""
Filtering stage: FASTQ splitting, quality filtering, and barcode correction.

This module handles the first stage of the pipeline, which includes
splitting input FASTQ files into chunks, running quality filters,
performing barcode detection and correction, and preparing BAM chunks
for downstream mapping.
"""

import glob
import gzip
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import time

from mfsflow import pipeline_modules
from mfsflow.bootstrap import run_barcode_discovery
from mfsflow.config import persist_run_config
from mfsflow.logging_utils import log_info
from mfsflow.path_layout import barcode_dir, config_dir, stats_dir
from mfsflow.processes import PROCESS_GROUP_OPTIONS, terminate_process_groups
from mfsflow.tool_runtime import resolve_mfs_accel


def _wait_for_process_slot(processes, log_path, stage_name):
    """Reap whichever child finishes first, leaving slower children running."""
    while processes:
        for index, proc in enumerate(processes):
            code = proc.poll()
            if code is not None:
                proc.wait()
                if code != 0:
                    raise RuntimeError(f"{stage_name} failed (rc={code}). Check {log_path} for details.")
                processes.pop(index)
                return
        time.sleep(0.05)


def _wait_for_filter_slot(processes, log_path):
    """Backward-compatible wrapper for fqfilter scheduling tests/callers."""
    return _wait_for_process_slot(processes, log_path, "fqfilter")


def _parse_barcode_binning(barcode_opts, default=0):
    raw = (barcode_opts or {}).get("BarcodeBinning")
    if raw is None:
        return default
    if isinstance(raw, bool):
        return int(raw)
    if isinstance(raw, str):
        raw = raw.strip()
        if not raw:
            return default
        lowered = raw.lower()
        if lowered in ("true", "yes", "on"):
            return 1
        if lowered in ("false", "no", "off"):
            return 0
    try:
        return int(raw)
    except (TypeError, ValueError):
        return default


def _recommended_direct_group_jobs(groups, num_threads, use_rust=False):
    """Return a CPU-aware batch count for samplesheet FASTQ groups.

    A plain group or Rust fqfilter group is dominated by one process. A
    compressed PE group under Python fqfilter.py additionally starts two pigz
    readers, so launching one process per CPU would oversubscribe the host.
    """
    groups = list(groups or [])
    if not groups:
        return 1
    has_gzip = any(
        str(group.get(key, "")).lower().endswith(".gz")
        for group in groups
        for key in ("read1", "read2")
        if group.get(key)
    )
    is_paired = any(group.get("read2") for group in groups)
    worker_cost = 1
    if has_gzip and not use_rust:
        worker_cost += 2 if is_paired else 1
    return max(1, min(len(groups), max(1, int(num_threads) // worker_cost)))


def _config_bool(value, default=False):
    if value is None:
        return default
    if isinstance(value, str):
        return value.strip().lower() in {"1", "true", "yes", "y", "on"}
    return bool(value)


def _parse_base_definition_ranges(definition):
    parts = definition if isinstance(definition, list) else str(definition).split(";")
    parsed = {}
    for part in parts:
        match = re.match(r"(\w+)\((.*)\)", str(part).strip())
        if not match:
            continue
        key, val = match.groups()
        ranges = []
        for r in val.split(","):
            start, end = map(int, r.split("-"))
            ranges.append([start - 1, end])
        parsed[key] = ranges
    return parsed


def _build_rust_fqfilter_spec(
    config,
    suffix,
    tmp_merge_path,
    project,
    direct_fastq=False,
    group_start=None,
    group_end=None,
):
    """Build a JSON spec matching fqfilter.py's exact config and chunk layout."""
    sequence_files = config.get("sequence_files", {})
    if isinstance(sequence_files, dict):
        def _seq_key(k):
            m = re.search(r"(\d+)", str(k))
            return int(m.group(1)) if m else str(k)

        seq_entries = [sequence_files[k] for k in sorted(sequence_files.keys(), key=_seq_key)]
    elif isinstance(sequence_files, list):
        seq_entries = list(sequence_files)
    else:
        seq_entries = []

    filenames = [e["name"] for e in seq_entries if isinstance(e, dict) and e.get("name")]
    base_definitions = [
        _parse_base_definition_ranges(e.get("base_definition", []))
        for e in seq_entries
        if isinstance(e, dict)
    ]
    patterns = []
    for e in seq_entries:
        if not isinstance(e, dict):
            continue
        pat = e.get("find_pattern", "character(0)")
        if pat is None or pat == "character(0)":
            patterns.append(None)
            continue
        pat_str = str(pat)
        if ";" in pat_str:
            seq_part, mm_part = pat_str.split(";", 1)
            patterns.append({"seq": seq_part, "max_mm": int(mm_part)})
        else:
            patterns.append({"seq": pat_str, "max_mm": 1})

    cutoffs = config.get("filter_cutoffs", {}) or {}
    if isinstance(cutoffs.get("BC_filter"), dict):
        bc_filter = [
            int(cutoffs["BC_filter"]["num_bases"]),
            int(cutoffs["BC_filter"]["phred"]),
        ]
    else:
        bc_filter = [int(x) for x in str(cutoffs["BC_filter"]).split()]

    if isinstance(cutoffs.get("UMI_filter"), dict):
        umi_filter = [
            int(cutoffs["UMI_filter"]["num_bases"]),
            int(cutoffs["UMI_filter"]["phred"]),
        ]
    else:
        umi_filter = [int(x) for x in str(cutoffs["UMI_filter"]).split()]

    raw_groups = []
    fastq_groups = config.get("fastq_groups") or []
    if fastq_groups:
        start = 0 if group_start is None else max(0, group_start)
        end = len(fastq_groups) if group_end is None else min(len(fastq_groups), group_end)
        for row in fastq_groups[start:end]:
            raw_groups.append({"files": [row["read1"], row["read2"]], "fixed_bc": row["barcode"]})
    elif len(filenames) < 2:
        raw_groups.append({"files": filenames, "fixed_bc": None})
    else:
        r1_files = [x.strip() for x in str(filenames[0]).split(",") if x.strip()]
        r2_files = [x.strip() for x in str(filenames[1]).split(",") if x.strip()]
        if len(r1_files) != len(r2_files):
            raise ValueError(f"R1/R2 FASTQ count mismatch: {len(r1_files)} vs {len(r2_files)}")
        for r1, r2 in zip(r1_files, r2_files):
            raw_groups.append({"files": [r1, r2], "fixed_bc": None})

    resolved_groups = []
    for group in raw_groups:
        group_files = []
        missing_files = []
        for fpath in group["files"]:
            if direct_fastq:
                if os.path.exists(fpath):
                    group_files.append(fpath)
                else:
                    missing_files.append(fpath)
            else:
                base_name = os.path.basename(fpath)
                if base_name.endswith(".gz"):
                    base_name = base_name[:-3]
                if base_name.endswith(".fastq"):
                    base_name = base_name[:-6]
                elif base_name.endswith(".fq"):
                    base_name = base_name[:-3]
                chunk_gz = os.path.join(tmp_merge_path, f"{base_name}{suffix}.gz")
                chunk_plain = os.path.join(tmp_merge_path, f"{base_name}{suffix}")
                if os.path.exists(chunk_gz):
                    group_files.append(chunk_gz)
                elif os.path.exists(chunk_plain):
                    group_files.append(chunk_plain)
                else:
                    missing_files.append(fpath)

        if missing_files:
            if not direct_fastq and len(missing_files) == len(group["files"]):
                continue
            raise FileNotFoundError(
                f"Missing FASTQ mate/chunk for prefix {suffix}: {', '.join(missing_files)}"
            )
        resolved_groups.append({"files": group_files, "fixed_bc": group["fixed_bc"]})

    return {
        "groups": resolved_groups,
        "base_definitions": base_definitions,
        "patterns": patterns,
        "bc_filter": bc_filter,
        "umi_filter": umi_filter,
        "out_bam": os.path.join(tmp_merge_path, f"{project}{suffix}.raw.tagged.bam"),
        "out_bc_stats": os.path.join(tmp_merge_path, f"{project}{suffix}.BCstats.txt"),
        "out_q30_stats": os.path.join(tmp_merge_path, f"{project}{suffix}.Q30stats.txt"),
        "read_limit": 0,
        "threads": 1,
        "command_line": f"mfs-accel fqfilter {suffix}",
    }


def _build_rust_streaming_fqfilter_spec(
    config,
    chunk_suffixes,
    tmp_merge_path,
    project,
    threads,
    stats_tag="stream",
):
    """Build a streaming spec reading original FASTQs and sharding to out_bams."""
    base_spec = _build_rust_fqfilter_spec(
        config,
        chunk_suffixes[0],
        tmp_merge_path,
        project,
        direct_fastq=True,
    )
    return {
        "groups": base_spec["groups"],
        "base_definitions": base_spec["base_definitions"],
        "patterns": base_spec["patterns"],
        "bc_filter": base_spec["bc_filter"],
        "umi_filter": base_spec["umi_filter"],
        "out_bams": [
            os.path.join(tmp_merge_path, f"{project}{suffix}.raw.tagged.bam")
            for suffix in chunk_suffixes
        ],
        "out_bc_stats": os.path.join(tmp_merge_path, f"{project}.{stats_tag}.BCstats.txt"),
        "out_q30_stats": os.path.join(tmp_merge_path, f"{project}.{stats_tag}.Q30stats.txt"),
        "read_limit": 0,
        "threads": max(1, int(threads)),
        "command_line": "mfs-accel fqfilter-stream",
    }


def _clear_previous_filtering_outputs(runtime):
    """Remove generated Filtering data before a full stage rerun."""
    removed = 0
    os.makedirs(runtime.tmp_merge_path, exist_ok=True)
    for entry in os.scandir(runtime.tmp_merge_path):
        if entry.is_dir(follow_symlinks=False):
            shutil.rmtree(entry.path)
        else:
            os.unlink(entry.path)
        removed += 1

    project = runtime.project
    candidates = [
        os.path.join(runtime.analysis_dir, f"{project}.BCstats.txt"),
        os.path.join(runtime.analysis_dir, "stats", f"{project}.q30_stats.tsv"),
        os.path.join(runtime.analysis_dir, "stats", f"{project}.unused_bc_stats.json"),
        os.path.join(runtime.analysis_dir, f"{project}.filtered.tagged.umi.unmapped.bam"),
        os.path.join(runtime.analysis_dir, f"{project}.filtered.tagged.internal.unmapped.bam"),
    ]
    candidates.extend(glob.glob(os.path.join(barcode_dir(runtime.analysis_dir), f"{project}.*")))
    for path in candidates:
        for target in (path, path + ".bai") if path.endswith(".bam") else (path,):
            if os.path.isfile(target) or os.path.islink(target):
                os.unlink(target)
                removed += 1
    if removed:
        log_info(f"Removed {removed} stale Filtering artifact(s) before rerun.")


def estimate_avg_line_len(path, sample_lines=1000):
    """Estimate average line length from a FASTQ file by sampling.
    
    Args:
        path (str): Path to FASTQ file (optionally gzipped).
        sample_lines (int, optional): Number of lines to sample. Defaults to 1000.
        
    Returns:
        float: Average line length in bytes.
    """
    opener = gzip.open if path.endswith(".gz") else open
    total = 0
    n = 0
    with opener(path, "rb") as fh:
        for _ in range(sample_lines):
            line = fh.readline()
            if not line:
                break
            total += len(line)
            n += 1
    return (total / n) if n else 0.0


def _make_weighted_group_batches(groups, max_jobs):
    """Reorder FASTQ groups into contiguous batches balanced by compressed bytes."""
    groups = list(groups)
    if not groups:
        return [], [], []
    batch_count = max(1, min(len(groups), int(max_jobs)))
    bins = [{"groups": [], "bytes": 0} for _ in range(batch_count)]

    def group_size(group):
        total = 0
        for key in ("read1", "read2"):
            path = group.get(key)
            if path and os.path.isfile(path):
                total += os.path.getsize(path)
        return total

    weighted = [(index, group, group_size(group)) for index, group in enumerate(groups)]
    weighted.sort(key=lambda item: (-item[2], item[0]))
    for _original_index, group, size in weighted:
        target = min(range(batch_count), key=lambda index: (bins[index]["bytes"], len(bins[index]["groups"]), index))
        bins[target]["groups"].append(group)
        bins[target]["bytes"] += size

    ordered = []
    batches = []
    loads = []
    for index, bucket in enumerate(bins):
        start = len(ordered)
        ordered.extend(bucket["groups"])
        end = len(ordered)
        batches.append((f".group_{index:03d}", start, end))
        loads.append(bucket["bytes"])
    return ordered, batches, loads


def run_filtering_stage(runtime, timer, run_stage_cmd, run_log):
    config = runtime.config
    project = runtime.project
    out_dir = runtime.out_dir
    num_threads = runtime.num_threads
    python_exec = runtime.python_exec
    samtools = runtime.tools.samtools
    pigz = runtime.tools.pigz
    seqkit = runtime.tools.seqkit
    exec_env = runtime.exec_env
    analysis_dir = runtime.analysis_dir
    tmp_merge_path = runtime.tmp_merge_path
    yaml_file = runtime.yaml_file
    resolve_script = runtime.resolve_script

    log_info("Starting Filtering Stage")
    _clear_previous_filtering_outputs(runtime)

    f1_str = config.get("sequence_files", {}).get("file1", {}).get("name", "")
    f2_str = config.get("sequence_files", {}).get("file2", {}).get("name", "")

    fq1_files = [f.strip() for f in f1_str.split(",")] if f1_str else []
    fq2_files = [f.strip() for f in f2_str.split(",")] if f2_str else []

    if not fq1_files:
        raise ValueError("No file1 found in YAML configuration.")

    use_rust_filtering = _config_bool(
        config.get("performance_opts", {}).get("use_rust_filtering"),
        default=True,
    )
    use_rust_streaming = _config_bool(
        config.get("performance_opts", {}).get("use_rust_streaming_filter"),
        default=True,
    )
    mfs_accel_exec = resolve_mfs_accel(config) if use_rust_filtering else None

    fastq_groups = config.get("fastq_groups") or []
    direct_group_jobs = _recommended_direct_group_jobs(
        fastq_groups,
        num_threads,
        use_rust=bool(mfs_accel_exec),
    )
    direct_samplesheet_groups = (
        config.get("barcode_source") == "samplesheet_barcode"
        # Keep splitting for one-to-five large files; direct mode is intended
        # for the many-small-FASTQ samplesheet layout.
        and len(fastq_groups) >= min(6, max(2, direct_group_jobs))
    )

    total_size_bytes = 0
    first_fq = fq1_files[0]

    for path in fq1_files:
        if path.endswith(".gz"):
            total_size_bytes += os.path.getsize(path) * 3
        else:
            total_size_bytes += os.path.getsize(path)

    avg_line_len = estimate_avg_line_len(first_fq, sample_lines=1000)
    if avg_line_len <= 0:
        raise ValueError(f"Failed to estimate average line length for {first_fq}")

    total_lines_est = total_size_bytes / avg_line_len
    # Keep two chunks queued per CPU so uneven FASTQ content does not leave
    # workers idle near the end of filtering. Cap the file count to avoid
    # excessive metadata overhead on shared filesystems.
    split_parts = max(1, min(64, max(1, num_threads) * 2))

    lines_per_chunk = int(math.ceil(total_lines_est / split_parts))
    rem = lines_per_chunk % 4
    if rem != 0:
        lines_per_chunk += 4 - rem
    if lines_per_chunk < 4000:
        lines_per_chunk = 4000

    log_info(f"Total input estimation: {int(total_lines_est / 4)} reads.")
    log_info(f"Split config: {split_parts} chunk parts, {lines_per_chunk} lines per chunk.")

    performance_opts = config.get("performance_opts") or {}
    expect_id_barcode_file = os.path.join(config_dir(out_dir), "expect_id_barcode.tsv")
    embedded_two_pass = False
    if _config_bool(performance_opts.get("embedded_barcode_two_pass")):
        barcode_opts = config.get("barcodes") or {}
        barcode_binning = _parse_barcode_binning(barcode_opts, default=0)
        if (
            mfs_accel_exec and use_rust_streaming
            and config.get("barcode_source") == "read_embedded_barcode"
            and config.get("sample", {}).get("sample_type", "").lower() in {"manual", "auto", "custom"}
            and barcode_opts.get("barcode_file")
            and (barcode_binning > 0 or barcode_opts.get("barcode_sharing"))
            and fq2_files and len(fq1_files) == len(fq2_files)
            and os.path.isfile(expect_id_barcode_file)
            and not _config_bool(performance_opts.get("stream_bc_correction"))
            and not _config_bool(performance_opts.get("drop_unassigned_bc"))
        ):
            try:
                help_output = subprocess.run(
                    [mfs_accel_exec, "fqfilter-stream", "--help"],
                    capture_output=True, text=True, env=exec_env,
                )
            except OSError as exc:
                log_info(f"Unable to probe Rust fqfilter-stream accelerator: {exc}")
            else:
                embedded_two_pass = help_output.returncode == 0 and "stats_only" in help_output.stdout
        if not embedded_two_pass:
            log_info("Embedded barcode two-pass mode unavailable for this configuration; using the existing BAM path.")
    fixed_barcode_direct = False
    if (
        mfs_accel_exec
        and config.get("barcode_source") == "samplesheet_barcode"
        and config.get("sample", {}).get("sample_type", "").lower() in {"manual", "auto", "custom", "external"}
        and fastq_groups
        and all(group.get("barcode") for group in fastq_groups)
        and os.path.isfile(expect_id_barcode_file)
        and _config_bool(performance_opts.get("direct_fixed_barcode_bam"), default=True)
        and not _config_bool(performance_opts.get("stream_bc_correction"))
        and not _config_bool(performance_opts.get("drop_unassigned_bc"))
    ):
        command = "fqfilter-stream" if use_rust_streaming and not direct_samplesheet_groups else "fqfilter"
        try:
            help_output = subprocess.run(
                [mfs_accel_exec, command, "--help"], capture_output=True, text=True, env=exec_env,
            )
        except OSError as exc:
            log_info(f"Unable to probe Rust {command} accelerator: {exc}")
        else:
            fixed_barcode_direct = (
                help_output.returncode == 0 and "--split-fixed-barcodes" in help_output.stdout
            )

    def fixed_outputs(suffixes, source):
        return [
            os.path.join(tmp_merge_path, f"{project}{suffix}.filtered.tagged.{source}.bam")
            for suffix in suffixes
        ]

    def enable_fixed_outputs(spec, suffixes, key):
        umi_outputs = fixed_outputs(suffixes, "umi")
        spec[key] = umi_outputs[0] if key == "out_bam" else umi_outputs
        spec["fixed_barcode_split"] = {
            "idmap": expect_id_barcode_file,
            "out_internal_bams": fixed_outputs(suffixes, "internal"),
        }

    def run_stream_filter(spec, split_barcodes):
        command = [mfs_accel_exec, "fqfilter-stream"]
        if split_barcodes:
            command.append("--split-fixed-barcodes")
        spec_path = os.path.join(tmp_merge_path, f"{project}.fqfilter_stream_spec.json")
        try:
            with open(spec_path, "w", encoding="utf-8") as handle:
                json.dump(spec, handle)
            run_stage_cmd(command + ["--spec", spec_path], "fqfilter-stream")
        finally:
            if os.path.exists(spec_path):
                os.remove(spec_path)

    if fixed_barcode_direct:
        # Samplesheet FASTQ groups always contain both mates. There is no
        # raw BAM for the legacy read-layout probe below.
        if config.get("read_layout") != "PE":
            config["read_layout"] = "PE"
            persist_run_config(config, yaml_file)
        log_info("Writing corrected UMI and Internal BAMs directly from samplesheet FASTQs.")

    direct_group_batches = []
    ran_streaming_filter = False
    if direct_samplesheet_groups:
        fastq_groups, direct_group_batches, batch_loads = _make_weighted_group_batches(
            fastq_groups,
            direct_group_jobs,
        )
        config["fastq_groups"] = fastq_groups
        persist_run_config(config, yaml_file)
        chunk_suffixes = [suffix for suffix, _start, _end in direct_group_batches]
        log_info(
            "Samplesheet direct FASTQ mode: "
            f"{len(fastq_groups)} FASTQ group(s), {len(direct_group_batches)} fqfilter batch(es), "
            f"compressed bytes/batch={','.join(str(value) for value in batch_loads)}; skipping split"
        )
    elif mfs_accel_exec and use_rust_streaming:
        stream_shards = max(1, min(64, max(1, num_threads)))
        chunk_suffixes = [f".part_{idx:03d}" for idx in range(1, stream_shards + 1)]
        if embedded_two_pass:
            log_info("Embedded barcode two-pass mode: counting barcodes and Q30 without writing raw BAM.")
        else:
            log_info(
                f"Rust streaming FASTQ mode ({mfs_accel_exec}): skipping split_fastq, "
                f"streaming directly into {len(chunk_suffixes)} BAM shard(s)"
            )
        section = "Filtering: embedded barcode stats-only" if embedded_two_pass else "Filtering: Rust fqfilter-stream"
        with timer.section(section, f"shards={len(chunk_suffixes)};threads={num_threads}"):
            stream_spec = _build_rust_streaming_fqfilter_spec(
                config,
                chunk_suffixes,
                tmp_merge_path,
                project,
                num_threads,
            )
            if embedded_two_pass:
                run_stream_filter({**stream_spec, "stats_only": True, "out_bams": []}, False)
            elif fixed_barcode_direct:
                enable_fixed_outputs(stream_spec, chunk_suffixes, "out_bams")
                run_stream_filter(stream_spec, True)
            else:
                run_stream_filter(stream_spec, False)
        ran_streaming_filter = True
    else:
        with timer.section("Filtering: split FASTQ", f"parts={split_parts};lines_per_chunk={lines_per_chunk};threads={num_threads}"):
            chunk_suffixes = pipeline_modules.split_fastq(
                fq1_files,
                num_threads,
                lines_per_chunk,
                tmp_merge_path,
                project,
                pigz,
                seqkit,
                fq2_files,
                False,
                split_parts,
            )

    if not ran_streaming_filter:
        if mfs_accel_exec:
            log_info(f"Running Rust mfs-accel fqfilter on chunks ({mfs_accel_exec})")
        else:
            log_info("Running fqfilter.py on chunks")

        with timer.section("Filtering: fqfilter chunks", f"chunks={len(chunk_suffixes)}"):
            processes = []
            spec_paths = []
            # Normal split chunks are uncompressed, so each fqfilter child owns
            # one main CPU and can be scheduled independently. Direct samplesheet
            # groups may start pigz readers; one pigz thread per reader avoids
            # oversubscription while keeping the Python filter workers busy.
            max_filter_jobs = max(1, min(len(chunk_suffixes), max(1, num_threads)))
            fqfilter_pigz_threads = 1
            log_info(
                "fqfilter parallel jobs: "
                f"{max_filter_jobs}; pigz threads/job: {fqfilter_pigz_threads}"
            )

            batch_by_suffix = {suffix: (start, end) for suffix, start, end in direct_group_batches}
            try:
                for suffix in chunk_suffixes:
                    if mfs_accel_exec:
                        start, end = batch_by_suffix[suffix] if direct_samplesheet_groups else (None, None)
                        spec_payload = _build_rust_fqfilter_spec(
                            config,
                            suffix,
                            tmp_merge_path,
                            project,
                            direct_fastq=direct_samplesheet_groups,
                            group_start=start,
                            group_end=end,
                        )
                        if fixed_barcode_direct:
                            enable_fixed_outputs(spec_payload, [suffix], "out_bam")
                        spec_path = os.path.join(tmp_merge_path, f"{project}{suffix}.fqfilter_spec.json")
                        with open(spec_path, "w", encoding="utf-8") as handle:
                            json.dump(spec_payload, handle)
                        spec_paths.append(spec_path)
                        cmd = [mfs_accel_exec, "fqfilter", "--spec", spec_path]
                        if fixed_barcode_direct:
                            cmd.append("--split-fixed-barcodes")
                    else:
                        cmd = [python_exec, resolve_script("fqfilter.py"), yaml_file, pigz, suffix]
                        cmd.extend(["--pigz-threads", str(fqfilter_pigz_threads)])
                        if direct_samplesheet_groups:
                            start, end = batch_by_suffix[suffix]
                            cmd.extend(["--direct-fastq", "--group-start", str(start), "--group-end", str(end)])

                    processes.append(subprocess.Popen(
                        cmd, stdout=run_log, stderr=subprocess.STDOUT, env=exec_env, **PROCESS_GROUP_OPTIONS,
                    ))
                    if len(processes) >= max_filter_jobs:
                        _wait_for_filter_slot(processes, runtime.log_path)

                while processes:
                    _wait_for_filter_slot(processes, runtime.log_path)
            finally:
                terminate_process_groups(processes)
                for spec_path in spec_paths:
                    if os.path.exists(spec_path):
                        os.remove(spec_path)

        log_info("Cleaning up temporary FASTQ chunks...")
        with timer.section("Filtering: cleanup FASTQ chunks"):
            cleanup_candidates = (
                glob.glob(os.path.join(tmp_merge_path, "*.part_*"))
                + glob.glob(os.path.join(tmp_merge_path, "*.part_*.gz"))
                + glob.glob(os.path.join(tmp_merge_path, "*.fq.part_*"))
                + glob.glob(os.path.join(tmp_merge_path, "*.fq.part_*.gz"))
                + glob.glob(os.path.join(tmp_merge_path, "*.fastq.part_*"))
                + glob.glob(os.path.join(tmp_merge_path, "*.fastq.part_*.gz"))
            )
            removed_chunks = 0
            for path in cleanup_candidates:
                if not os.path.exists(path):
                    continue
                base = os.path.basename(path)
                if base.endswith(".bam") or base.endswith(".bai") or base.endswith(".txt"):
                    continue
                if ".raw.tagged." in base or ".filtered.tagged." in base:
                    continue
                os.remove(path)
                removed_chunks += 1
            log_info(f"Removed temporary FASTQ chunks: {removed_chunks}")

    log_info("Merging BAM Stats")
    with timer.section("Filtering: merge BAM stats"):
        detected_layout = pipeline_modules.merge_bam_stats(
            tmp_merge_path, project, analysis_dir, yaml_file, samtools,
        )
        if detected_layout in ("SE", "PE"):
            config["read_layout"] = detected_layout

    bc_bin_table = os.path.join(barcode_dir(analysis_dir), f"{project}.BCbinning.txt")
    if config.get("barcode_source") == "samplesheet_barcode":
        if config.get("sample", {}).get("sample_type", "").lower() == "discover":
            log_info("Samplesheet + discover: detecting sample type from injected barcode read counts")
            with timer.section("Filtering: barcode discovery"):
                run_barcode_discovery(config, project, analysis_dir)
        log_info("Samplesheet barcode mode: skipping barcode detection/binning")
        bc_bin_for_correction = os.devnull
    else:
        if config.get("sample", {}).get("sample_type", "").lower() == "discover":
            log_info("Running Barcode Discovery")
            with timer.section("Filtering: barcode discovery"):
                run_barcode_discovery(config, project, analysis_dir)
        log_info("Running Barcode Detection")
        run_stage_cmd([python_exec, resolve_script("barcode_detection.py"), yaml_file], "BCdetection")
        bc_bin_for_correction = bc_bin_table

    if embedded_two_pass:
        if not os.path.isfile(bc_bin_for_correction):
            raise FileNotFoundError(f"Expected barcode correction table not found: {bc_bin_for_correction}")
        if config.get("read_layout") != "PE":
            config["read_layout"] = "PE"
            persist_run_config(config, yaml_file)
        correction_spec = _build_rust_streaming_fqfilter_spec(
            config, chunk_suffixes, tmp_merge_path, project, num_threads,
            stats_tag="correction",
        )
        enable_fixed_outputs(correction_spec, chunk_suffixes, "out_bams")
        correction_spec["fixed_barcode_split"]["binmap"] = bc_bin_for_correction
        with timer.section("Filtering: embedded barcode direct BAM", f"shards={len(chunk_suffixes)}"):
            run_stream_filter(correction_spec, True)

    if fixed_barcode_direct or embedded_two_pass:
        umi_chunks = fixed_outputs(chunk_suffixes, "umi")
        int_chunks = fixed_outputs(chunk_suffixes, "internal")
        for path in umi_chunks + int_chunks:
            if not os.path.isfile(path):
                raise FileNotFoundError(f"Expected direct-output BAM not found: {path}")
        return umi_chunks, int_chunks

    umi_chunks = []
    int_chunks = []
    if config.get("barcode_source") == "samplesheet_barcode" or os.path.exists(bc_bin_table):
        stream_bc_correction = _config_bool(
            config.get("performance_opts", {}).get("stream_bc_correction"),
            default=False,
        )
        if stream_bc_correction:
            log_info("Using streaming BC correction during Mapping")
            with timer.section("Filtering: prepare raw BAM chunks for streaming correction", f"chunks={len(chunk_suffixes)}"):
                raw_chunks = []
                for suffix in chunk_suffixes:
                    raw_bam = os.path.join(tmp_merge_path, f"{project}{suffix}.raw.tagged.bam")
                    if not os.path.exists(raw_bam):
                        raise FileNotFoundError(f"Expected raw tagged chunk not found: {raw_bam}")
                    raw_chunks.append(raw_bam)
                umi_chunks = list(raw_chunks)
                int_chunks = list(raw_chunks)
        else:
            log_info("Correcting BC Tags")
            drop_unassigned_bc = _config_bool(
                config.get("performance_opts", {}).get("drop_unassigned_bc"),
            )
            with timer.section("Filtering: correct BC tags", f"chunks={len(chunk_suffixes)}"):
                correct_processes = []
                chunk_unused_paths = []
                max_correct_jobs = max(1, min(len(chunk_suffixes), max(1, num_threads)))
                try:
                    for suffix in chunk_suffixes:
                        raw_bam = os.path.join(tmp_merge_path, f"{project}{suffix}.raw.tagged.bam")
                        fixed_bam_umi = os.path.join(tmp_merge_path, f"{project}{suffix}.filtered.tagged.umi.bam")
                        fixed_bam_int = os.path.join(tmp_merge_path, f"{project}{suffix}.filtered.tagged.internal.bam")

                        umi_chunks.append(fixed_bam_umi)
                        int_chunks.append(fixed_bam_int)

                        if os.path.exists(fixed_bam_umi):
                            os.remove(fixed_bam_umi)
                        if os.path.exists(fixed_bam_int):
                            os.remove(fixed_bam_int)

                        if mfs_accel_exec:
                            cmd_args = [
                                mfs_accel_exec,
                                "correct-bc",
                                "--input",
                                raw_bam,
                                "--out-umi",
                                fixed_bam_umi,
                                "--out-internal",
                                fixed_bam_int,
                                "--binmap",
                                bc_bin_for_correction,
                                "--idmap",
                                expect_id_barcode_file,
                            ]
                        else:
                            cmd_args = [
                                python_exec,
                                resolve_script("correct_BCtag.py"),
                                raw_bam,
                                fixed_bam_umi,
                                fixed_bam_int,
                                bc_bin_for_correction,
                                expect_id_barcode_file,
                            ]
                        if drop_unassigned_bc:
                            chunk_unused_path = os.path.join(
                                tmp_merge_path, f"{project}{suffix}.unused_bc.json"
                            )
                            if os.path.exists(chunk_unused_path):
                                os.remove(chunk_unused_path)
                            chunk_unused_paths.append(chunk_unused_path)
                            cmd_args.extend(["--drop-unassigned", "--unused-stats-out", chunk_unused_path])
                        correct_processes.append(
                            subprocess.Popen(
                                cmd_args,
                                stdout=run_log,
                                stderr=subprocess.STDOUT,
                                env=exec_env,
                                **PROCESS_GROUP_OPTIONS,
                            )
                        )
                        if len(correct_processes) >= max_correct_jobs:
                            _wait_for_process_slot(correct_processes, runtime.log_path, "correct_BCtag")

                    while correct_processes:
                        _wait_for_process_slot(correct_processes, runtime.log_path, "correct_BCtag")
                finally:
                    terminate_process_groups(correct_processes)

                if drop_unassigned_bc:
                    total_unused_bc = 0
                    for chunk_unused_path in chunk_unused_paths:
                        if os.path.isfile(chunk_unused_path):
                            with open(chunk_unused_path, "r", encoding="utf-8") as handle:
                                payload = json.load(handle)
                            total_unused_bc += int(payload.get("unused_bc_reads", 0))
                            os.remove(chunk_unused_path)
                    unused_stats_dir = stats_dir(analysis_dir)
                    os.makedirs(unused_stats_dir, exist_ok=True)
                    unused_stats_path = os.path.join(unused_stats_dir, f"{project}.unused_bc_stats.json")
                    fd, tmp_unused_path = tempfile.mkstemp(
                        prefix=f".{project}.unused_bc.",
                        suffix=".tmp",
                        dir=unused_stats_dir,
                    )
                    os.close(fd)
                    try:
                        with open(tmp_unused_path, "w", encoding="utf-8") as handle:
                            json.dump({"unused_bc_reads": total_unused_bc}, handle)
                        os.replace(tmp_unused_path, unused_stats_path)
                    finally:
                        if os.path.exists(tmp_unused_path):
                            os.unlink(tmp_unused_path)
                    log_info(
                        f"Dropped {total_unused_bc} unassigned-BC read pair(s) before Mapping "
                        f"(recorded in {unused_stats_path})."
                    )

                for suffix in chunk_suffixes:
                    raw_bam = os.path.join(tmp_merge_path, f"{project}{suffix}.raw.tagged.bam")
                    if os.path.exists(raw_bam):
                        os.remove(raw_bam)

        log_info("Skipping physical merge of chunks (will stream to STAR)...")

    return umi_chunks, int_chunks
