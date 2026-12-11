"""Stage artifact manifests, success markers, and resume validation."""

import glob
import json
import os
import shutil
import subprocess
import gzip
import hashlib
import zlib
from datetime import datetime
from pathlib import Path

from mfsflow.path_layout import expression_dir, stage_state_dir, stats_dir
from mfsflow.read_stats import load_read_stats
from mfsflow.stages import COUNTING, FILTERING, MAPPING, SUMMARISING


def _nonempty_file(path):
    return os.path.isfile(path) and os.path.getsize(path) > 0


def _config_bool(value, default=False):
    """Interpret YAML booleans plus quoted yes/no values consistently."""
    if value is None:
        return default
    if isinstance(value, str):
        return value.strip().lower() in {"1", "true", "yes", "y", "on"}
    return bool(value)


def _drop_unassigned_bc_enabled(runtime):
    performance_opts = (runtime.config or {}).get("performance_opts") or {}
    return _config_bool(performance_opts.get("drop_unassigned_bc"), default=False)


def _stream_bc_correction_enabled(runtime):
    performance_opts = (runtime.config or {}).get("performance_opts") or {}
    return _config_bool(performance_opts.get("stream_bc_correction"), default=False)


def _unused_bc_stats_path(runtime):
    return os.path.join(stats_dir(runtime.out_dir), f"{runtime.project}.unused_bc_stats.json")


def _artifact_record(path):
    stat = os.stat(path)
    return {
        "path": os.path.abspath(path),
        "size_bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
        "modified_at": datetime.fromtimestamp(stat.st_mtime).isoformat(timespec="seconds"),
    }


def _config_digest(config, digest_version=2):
    stable_config = json.loads(json.dumps(config, default=str))
    # The requested resume stage changes between runs and is not an analysis
    # parameter, so it must not invalidate an earlier stage manifest.
    stable_config.pop("which_Stage", None)
    stable_config.pop("which_stage", None)
    sample_config = stable_config.get("sample")
    if isinstance(sample_config, dict):
        for key in list(sample_config):
            if key.startswith("discovered_"):
                sample_config.pop(key, None)
    stable_config.pop("_analysis_failed", None)
    stable_config.pop("tool_versions", None)
    if digest_version >= 2:
        # Execution placement and parallelism may change during a resume without
        # changing the analytical inputs or requested outputs.
        stable_config.pop("num_threads", None)
        stable_config.pop("toolkit_directory", None)
        performance = stable_config.get("performance_opts")
        if isinstance(performance, dict):
            for key in (
                "tmp_root",
                "tool_cache",
                "min_free_gb",
                "disk_space_multiplier",
                "max_dge_workers",
                "bam_sort_threads",
                "bam_sort_memory_mb",
                "samtools_view_threads",
                "star_genome_load",
                "embedded_barcode_two_pass",
            ):
                performance.pop(key, None)
    encoded = json.dumps(stable_config, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


# Compressed-size threshold (bytes) for the lightweight gzip check performed
# immediately after Counting. Resume validation always requests a full stream
# read, regardless of file size.
_GZIP_FULL_CHECK_MAX_BYTES = 64 * 1024 * 1024


def _validate_gzip(path, label, full_check=True):
    try:
        size = os.path.getsize(path)
        if size == 0:
            raise RuntimeError(f"{label} is empty: {path}")
        with gzip.open(path, "rb") as handle:
            # Always confirm we can actually decompress data from the stream.
            if not handle.read(1):
                raise RuntimeError(f"{label} is empty after decompression: {path}")
            if full_check or size <= _GZIP_FULL_CHECK_MAX_BYTES:
                # Small file: read the whole stream to catch mid-stream corruption.
                while handle.read(1024 * 1024):
                    pass
    except (OSError, EOFError, gzip.BadGzipFile, zlib.error) as exc:
        raise RuntimeError(f"{label} is corrupt or unreadable: {path}: {exc}") from exc


def _count_nonempty_gzip_lines(path, label):
    try:
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            return sum(1 for line in handle if line.strip())
    except (OSError, EOFError, gzip.BadGzipFile, UnicodeError, zlib.error) as exc:
        raise RuntimeError(f"{label} is corrupt or unreadable: {path}: {exc}") from exc


def _read_matrix_dimensions(path):
    """Read Matrix Market dimensions without materialising the sparse matrix."""
    try:
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            header = handle.readline().strip()
            if not header.startswith("%%MatrixMarket matrix coordinate"):
                raise RuntimeError(f"invalid Matrix Market header: {path}")
            for line in handle:
                line = line.strip()
                if not line or line.startswith("%"):
                    continue
                fields = line.split()
                if len(fields) != 3:
                    raise RuntimeError(f"invalid Matrix Market dimensions: {path}")
                rows, columns, entries = (int(value) for value in fields)
                if rows < 0 or columns < 0 or entries < 0:
                    raise RuntimeError(f"negative Matrix Market dimensions: {path}")
                return rows, columns, entries
    except RuntimeError:
        raise
    except (OSError, EOFError, gzip.BadGzipFile, UnicodeError, ValueError, zlib.error) as exc:
        raise RuntimeError(f"invalid Matrix Market file: {path}: {exc}") from exc
    raise RuntimeError(f"Matrix Market dimensions are missing: {path}")


def _validate_matrix_entries(path, rows=None, columns=None, declared_entries=None):
    """Validate Matrix Market coordinate rows during full resume checks."""
    try:
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            header = handle.readline().strip()
            if not header.startswith("%%MatrixMarket matrix coordinate"):
                raise RuntimeError(f"invalid Matrix Market header: {path}")
            dimensions_seen = False
            actual_entries = 0
            for line_number, line in enumerate(handle, start=1):
                line = line.strip()
                if not line or line.startswith("%"):
                    continue
                if not dimensions_seen:
                    fields = line.split()
                    if len(fields) != 3:
                        raise RuntimeError(f"invalid Matrix Market dimensions: {path}")
                    try:
                        actual_rows, actual_columns, actual_entries_declared = (
                            int(value) for value in fields
                        )
                    except ValueError as exc:
                        raise RuntimeError(f"invalid Matrix Market dimensions: {path}") from exc
                    if rows is not None and (
                        actual_rows != rows
                        or actual_columns != columns
                        or actual_entries_declared != declared_entries
                    ):
                        raise RuntimeError(
                            f"Matrix Market dimensions changed while validating: {path}"
                        )
                    rows, columns, declared_entries = (
                        actual_rows,
                        actual_columns,
                        actual_entries_declared,
                    )
                    dimensions_seen = True
                    continue
                fields = line.split()
                if len(fields) != 3:
                    raise RuntimeError(
                        f"invalid Matrix Market entry at line {line_number}: {path}"
                    )
                try:
                    row, column = int(fields[0]), int(fields[1])
                except ValueError as exc:
                    raise RuntimeError(
                        f"invalid Matrix Market index at line {line_number}: {path}"
                    ) from exc
                try:
                    value = int(fields[2])
                except ValueError as exc:
                    raise RuntimeError(
                        f"invalid Matrix Market value at line {line_number}: {path}"
                    ) from exc
                if not (1 <= row <= rows and 1 <= column <= columns):
                    raise RuntimeError(
                        f"Matrix Market index out of range at line {line_number}: {path}"
                    )
                if value < 0:
                    raise RuntimeError(
                        f"negative Matrix Market value at line {line_number}: {path}"
                    )
                actual_entries += 1
            if not dimensions_seen:
                raise RuntimeError(f"Matrix Market dimensions are missing: {path}")
            if actual_entries != declared_entries:
                raise RuntimeError(
                    f"Matrix Market nnz mismatch in {path}: header declares "
                    f"{declared_entries}, found {actual_entries} entries"
                )
            return rows, columns, declared_entries
    except RuntimeError:
        raise
    except (OSError, EOFError, gzip.BadGzipFile, UnicodeError, zlib.error) as exc:
        raise RuntimeError(f"Expression matrix is corrupt or unreadable: {path}: {exc}") from exc


def _validate_mex_bundle(directory, full_check=False):
    """Validate one Matrix Market expression bundle and its dimensions."""
    matrix = os.path.join(directory, "matrix.mtx.gz")
    features = os.path.join(directory, "features.tsv.gz")
    barcodes = os.path.join(directory, "barcodes.tsv.gz")
    required = (matrix, features, barcodes)
    missing = [path for path in required if not _nonempty_file(path)]
    if missing:
        raise RuntimeError(
            "Incomplete expression matrix bundle: "
            f"{directory}; missing or empty: {', '.join(missing)}"
        )

    if full_check:
        # The full matrix pass validates gzip integrity, dimensions, indexes,
        # values, and nnz in one stream instead of decompressing matrix.mtx.gz
        # separately for each check.
        rows, columns, declared_entries = _validate_matrix_entries(matrix)
    else:
        _validate_gzip(matrix, "Expression matrix", full_check=False)
        rows, columns, declared_entries = _read_matrix_dimensions(matrix)
    feature_count = _count_nonempty_gzip_lines(features, "Expression features")
    barcode_count = _count_nonempty_gzip_lines(barcodes, "Expression barcodes")
    if rows != feature_count or columns != barcode_count:
        raise RuntimeError(
            "Expression matrix dimensions do not match annotations: "
            f"{directory} declares {rows} x {columns}, "
            f"but has {feature_count} features and {barcode_count} barcodes."
        )
    return rows, columns


def _validate_expression_bundles(runtime, full_check=False):
    """Validate all MEX directories produced for a Counting stage."""
    root = expression_dir(runtime.out_dir)
    counting_opts = runtime.config.get("counting_opts", {}) or {}
    bundle_names = ["exon.umi", "exon.read"]
    if _config_bool(counting_opts.get("introns", True), default=True):
        bundle_names.extend(("intron.umi", "intron.read", "inex.umi", "inex.read"))
    required_dirs = [os.path.join(root, f"{runtime.project}.{name}") for name in bundle_names]
    pattern = os.path.join(root, f"{runtime.project}.*")
    candidates = [path for path in glob.glob(pattern) if os.path.isdir(path)]
    bundle_dirs = [
        path for path in candidates
        if any(os.path.exists(os.path.join(path, name)) for name in (
            "matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"
        ))
    ]
    missing_required = [
        path for path in required_dirs
        if not all(_nonempty_file(os.path.join(path, name)) for name in (
            "matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"
        ))
    ]
    if missing_required:
        raise RuntimeError(
            "Counting is missing required expression matrix bundle(s): "
            + ", ".join(missing_required)
        )
    if not bundle_dirs:
        raise RuntimeError(
            f"Counting completed but no expression matrix bundle was found under: {root}"
        )
    reference_shape = None
    for directory in sorted(set(bundle_dirs) | set(required_dirs)):
        shape = _validate_mex_bundle(directory, full_check=full_check)
        if reference_shape is None:
            reference_shape = shape
        elif shape != reference_shape:
            raise RuntimeError(
                "Expression matrix bundles do not share dimensions: "
                f"{directory} has {shape[0]} x {shape[1]}, "
                f"expected {reference_shape[0]} x {reference_shape[1]}"
            )


def _validate_h5ad(path):
    """Validate the HDF5 container and the minimum AnnData structure."""
    try:
        with open(path, "rb") as handle:
            signature = handle.read(8)
            file_size = os.fstat(handle.fileno()).st_size
    except OSError as exc:
        raise RuntimeError(f"H5AD output is unreadable: {path}: {exc}") from exc
    if signature != b"\x89HDF\r\n\x1a\n" or file_size <= 8:
        raise RuntimeError(f"H5AD output is not a valid HDF5 file: {path}")

    try:
        import h5py
    except ImportError:
        # The project runtime declares h5py, but keep the lightweight package
        # and resume tests usable in dependency-free environments. The
        # production path below performs structural validation when h5py is
        # available; this fallback still rejects empty/signature-only files.
        return

    def axis_length(group, axis_name):
        index_name = group.attrs.get("_index")
        if isinstance(index_name, bytes):
            index_name = index_name.decode("utf-8")
        index_name = str(index_name or "_index")
        if index_name not in group:
            raise RuntimeError(f"H5AD {axis_name} index is missing: {path}")
        dataset = group[index_name]
        if len(dataset.shape) != 1:
            raise RuntimeError(f"H5AD {axis_name} index is not one-dimensional: {path}")
        return dataset.shape[0]

    try:
        with h5py.File(path, "r") as handle:
            missing = [name for name in ("X", "obs", "var") if name not in handle]
            if missing:
                raise RuntimeError(
                    f"H5AD is missing required structure ({', '.join(missing)}): {path}"
                )
            if not isinstance(handle["obs"], h5py.Group) or not isinstance(handle["var"], h5py.Group):
                raise RuntimeError(f"H5AD obs/var are not groups: {path}")

            x = handle["X"]
            if isinstance(x, h5py.Dataset):
                shape = tuple(x.shape)
            else:
                raw_shape = x.attrs.get("shape")
                if raw_shape is None:
                    raise RuntimeError(f"H5AD X matrix shape is missing: {path}")
                shape = tuple(int(value) for value in raw_shape)
                for name in ("data", "indices", "indptr"):
                    if name not in x:
                        raise RuntimeError(f"H5AD sparse X is missing {name}: {path}")

            if len(shape) != 2 or any(int(value) < 0 for value in shape):
                raise RuntimeError(f"H5AD X matrix shape is invalid: {path}")
            obs_count = axis_length(handle["obs"], "obs")
            var_count = axis_length(handle["var"], "var")
            if shape != (obs_count, var_count):
                raise RuntimeError(
                    f"H5AD X dimensions do not match obs/var: {path} "
                    f"({shape[0]} x {shape[1]} vs {obs_count} x {var_count})"
                )
    except RuntimeError:
        raise
    except (OSError, EOFError, ValueError, KeyError) as exc:
        raise RuntimeError(f"H5AD output is not a valid HDF5 file: {path}: {exc}") from exc


def _required_counting_bams(runtime):
    """Return requested Counting BAM outputs and their required indexes."""
    project = runtime.project
    out_dir = runtime.out_dir
    config = runtime.config
    make_sorted = _config_bool(config.get("make_sorted_bam", False), default=False)
    make_ub = _config_bool(config.get("make_ub_bam", False), default=False)
    if make_sorted:
        bam = os.path.join(
            out_dir,
            f"{project}.filtered.Aligned.GeneTagged.UBcorrected.sorted.bam",
        )
        return [(bam, bam + ".bai")]
    if make_ub:
        bam = os.path.join(
            out_dir,
            f"{project}.filtered.Aligned.GeneTagged.UBcorrected.bam",
        )
        return [(bam, None)]
    return []


def _validate_counting_qc(runtime):
    if _config_bool(runtime.config.get("make_stats"), default=True):
        load_read_stats(os.path.join(stats_dir(runtime.out_dir), f"{runtime.project}.read_stats.json"))


def _validate_required_counting_bams(runtime):
    for bam, index in _required_counting_bams(runtime):
        if not _nonempty_file(bam):
            raise RuntimeError(f"Counting is missing requested BAM output: {bam}")
        if index is not None and not _nonempty_file(index):
            raise RuntimeError(f"Counting is missing requested BAM index: {index}")


def _validate_required_h5ad(runtime):
    if not _config_bool(runtime.config.get("make_h5ad", True), default=True):
        return
    path = os.path.join(expression_dir(runtime.out_dir), f"{runtime.project}.h5ad")
    if not _nonempty_file(path):
        raise RuntimeError(f"Counting is missing required H5AD output: {path}")
    _validate_h5ad(path)


def _quickcheck_bams(runtime, paths, unmapped=False):
    """Validate BAM structure, allowing header-only targets for unmapped BAMs."""
    paths = list(paths)
    if not paths:
        return
    samtools = getattr(getattr(runtime, "tools", None), "samtools", None)
    samtools_available = bool(samtools) and (
        (os.path.isfile(str(samtools)) and os.access(str(samtools), os.X_OK))
        or shutil.which(str(samtools))
    )
    if samtools_available:
        command = [str(samtools), "quickcheck", "-v"]
        if unmapped:
            command.append("-u")
        command.extend(paths)
        try:
            result = subprocess.run(
                command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=600,
            )
        except subprocess.TimeoutExpired as exc:
            raise RuntimeError(f"BAM integrity check timed out: {paths[0]} ({len(paths)} file(s))") from exc
        except OSError as exc:
            raise RuntimeError(f"Could not run BAM integrity check with {samtools}: {exc}") from exc
        if result.returncode == 0:
            return
        if not unmapped:
            details = result.stdout.strip() or "samtools quickcheck returned a non-zero status"
            raise RuntimeError(f"BAM integrity check failed: {details}")
        # Unmapped BAMs lack @SQ headers; samtools < 1.10 (no -u support) rejects
        # them. Fall back to pysam which handles no-SQ BAMs natively.
    _pysam_validate_bams(paths)


def _pysam_validate_bams(paths):
    """Fallback validation for unmapped (no-SQ) BAMs when samtools is unavailable
    or lacks quickcheck -u support (samtools < 1.10)."""
    try:
        import pysam
    except ImportError as exc:
        raise RuntimeError(
            "BAM integrity validation requires either executable samtools or the pysam package."
        ) from exc
    failures = []
    for path in paths:
        try:
            with pysam.AlignmentFile(path, "rb", check_sq=False) as bam:
                check_truncation = getattr(bam, "check_truncation", None)
                if check_truncation is not None:
                    check_truncation()
                next(bam.fetch(until_eof=True), None)
        except Exception as exc:
            failures.append(f"{path}: {exc}")
    if failures:
        raise RuntimeError("BAM integrity check failed: " + "; ".join(failures))


def _glob_files(patterns):
    found = set()
    for pattern in patterns:
        found.update(path for path in glob.glob(pattern) if _nonempty_file(path))
    return sorted(found)


def stage_artifacts(runtime, stage):
    """Return key non-empty artifacts produced by a completed stage."""
    project = runtime.project
    out_dir = runtime.out_dir
    tmp_dir = runtime.tmp_merge_path

    if stage == FILTERING:
        patterns = [
            os.path.join(tmp_dir, f"{project}*.raw.tagged.bam"),
            os.path.join(tmp_dir, f"{project}*.filtered.tagged.umi.bam"),
            os.path.join(tmp_dir, f"{project}*.filtered.tagged.internal.bam"),
            os.path.join(out_dir, "barcodes", f"{project}.*"),
            os.path.join(out_dir, "stats", f"{project}.q30_stats.tsv"),
            os.path.join(out_dir, f"{project}.BCstats.txt"),
            os.path.join(out_dir, "config", "expect_id_barcode.tsv"),
        ]
        if not _stream_bc_correction_enabled(runtime):
            patterns.append(_unused_bc_stats_path(runtime))
        return _glob_files(patterns)
    if stage == MAPPING:
        patterns = [
            os.path.join(out_dir, f"{project}.filtered.tagged.*.Aligned.out.bam"),
            os.path.join(out_dir, f"{project}.filtered.tagged.*.Aligned.toTranscriptome.out.bam"),
        ]
        if _stream_bc_correction_enabled(runtime):
            patterns.append(_unused_bc_stats_path(runtime))
        return _glob_files(patterns)
    if stage == COUNTING:
        patterns = [
            os.path.join(expression_dir(out_dir), f"{project}.*", "matrix.mtx.gz"),
            os.path.join(expression_dir(out_dir), f"{project}.*", "barcodes.tsv.gz"),
            os.path.join(expression_dir(out_dir), f"{project}.*", "features.tsv.gz"),
            os.path.join(expression_dir(out_dir), f"{project}.h5ad"),
            os.path.join(out_dir, f"{project}.filtered.Aligned.GeneTagged*.bam"),
            os.path.join(stats_dir(out_dir), f"{project}.*saturation_dist.json"),
            os.path.join(stats_dir(out_dir), f"{project}.cell_matrix_stats.json"),
        ]
        if _config_bool(runtime.config.get("make_stats"), default=True):
            patterns.append(os.path.join(stats_dir(out_dir), f"{project}.read_stats.json"))
        return _glob_files(patterns)
    if stage == SUMMARISING:
        return _glob_files([
            os.path.join(stats_dir(out_dir), f"{project}.stats.tsv"),
            os.path.join(stats_dir(out_dir), f"{project}.saturation.tsv"),
            os.path.join(stats_dir(out_dir), f"{project}.geneBodyCoverage.txt"),
            os.path.join(stats_dir(out_dir), f"{project}.read_stats.json"),
        ])
    raise ValueError(f"Unknown stage: {stage}")


def _validate_stage_outputs(runtime, stage, artifacts):
    project = runtime.project
    out_dir = runtime.out_dir

    if stage == FILTERING:
        has_mapping_input = any(
            name.endswith((".raw.tagged.bam", ".filtered.tagged.umi.bam"))
            for name in artifacts
        )
        if not has_mapping_input:
            raise RuntimeError("Filtering completed but no non-empty Mapping input BAM chunks were found.")
        if _drop_unassigned_bc_enabled(runtime) and not _stream_bc_correction_enabled(runtime):
            unused_stats = _unused_bc_stats_path(runtime)
            if not _nonempty_file(unused_stats):
                raise RuntimeError(
                    f"Filtering completed with drop_unassigned_bc enabled but {unused_stats} is missing or empty."
                )
        _quickcheck_bams(runtime, [path for path in artifacts if path.endswith(".bam")], unmapped=True)
    elif stage == MAPPING:
        umi_bam = os.path.join(out_dir, f"{project}.filtered.tagged.umi.Aligned.out.bam")
        if not _nonempty_file(umi_bam):
            raise RuntimeError(f"Mapping completed but required UMI aligned BAM is missing or empty: {umi_bam}")
        if _drop_unassigned_bc_enabled(runtime) and _stream_bc_correction_enabled(runtime):
            unused_stats = _unused_bc_stats_path(runtime)
            if not _nonempty_file(unused_stats):
                raise RuntimeError(
                    f"Mapping completed with streaming drop_unassigned_bc enabled but {unused_stats} is missing or empty."
                )
        _quickcheck_bams(runtime, [path for path in artifacts if path.endswith(".bam")])
    elif stage == COUNTING:
        matrix = os.path.join(expression_dir(out_dir), f"{project}.exon.umi", "matrix.mtx.gz")
        if not _nonempty_file(matrix):
            raise RuntimeError(f"Counting completed but required expression matrix is missing or empty: {matrix}")
        _validate_expression_bundles(runtime, full_check=False)
        _validate_required_h5ad(runtime)
        _validate_required_counting_bams(runtime)
        _validate_counting_qc(runtime)
    elif stage == SUMMARISING and _config_bool(runtime.config.get("make_stats", True), default=True):
        table = os.path.join(stats_dir(out_dir), f"{project}.stats.tsv")
        if not _nonempty_file(table):
            raise RuntimeError(f"Summarising completed but required stats table is missing or empty: {table}")
    if stage == COUNTING:
        for path in artifacts:
            if path.endswith(".h5ad"):
                _validate_h5ad(path)


def invalidate_stage_success(runtime, stage):
    """Remove stale success state before executing a stage."""
    state_dir = stage_state_dir(runtime.out_dir)
    for suffix in (".success", ".manifest.json"):
        path = os.path.join(state_dir, f"{stage}{suffix}")
        if os.path.exists(path):
            os.remove(path)


def record_stage_success(runtime, stage, *, execution=None):
    """Validate outputs and atomically write a manifest and success marker."""
    artifacts = stage_artifacts(runtime, stage)
    _validate_stage_outputs(runtime, stage, artifacts)

    state_dir = Path(stage_state_dir(runtime.out_dir))
    state_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = state_dir / f"{stage}.manifest.json"
    marker_path = state_dir / f"{stage}.success"
    manifest_tmp = manifest_path.with_suffix(manifest_path.suffix + ".tmp")
    marker_tmp = marker_path.with_suffix(marker_path.suffix + ".tmp")
    payload = {
        "project": runtime.project,
        "stage": stage,
        "status": "success",
        "completed_at": datetime.now().isoformat(timespec="seconds"),
        "config_digest_version": 2,
        "config_sha256": _config_digest(runtime.config),
        "artifacts": [_artifact_record(path) for path in artifacts],
    }
    if execution is not None:
        payload["execution"] = execution
    try:
        manifest_tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        os.replace(manifest_tmp, manifest_path)
        marker_tmp.write_text(payload["completed_at"] + "\n", encoding="utf-8")
        os.replace(marker_tmp, marker_path)
    finally:
        for path in (manifest_tmp, marker_tmp):
            if path.exists():
                path.unlink()
    return manifest_path


def validate_stage_manifest(runtime, stage):
    """Validate a previously completed stage and all recorded artifacts."""
    state_dir = stage_state_dir(runtime.out_dir)
    manifest_path = os.path.join(state_dir, f"{stage}.manifest.json")
    marker_path = os.path.join(state_dir, f"{stage}.success")
    if not os.path.isfile(manifest_path) or not os.path.isfile(marker_path):
        raise RuntimeError(f"Stage {stage} has no complete success manifest.")

    try:
        with open(manifest_path, "r", encoding="utf-8") as handle:
            payload = json.load(handle)
    except (OSError, ValueError) as exc:
        raise RuntimeError(f"Stage {stage} manifest is unreadable: {manifest_path}: {exc}") from exc

    if payload.get("status") != "success" or payload.get("stage") != stage:
        raise RuntimeError(f"Stage {stage} manifest is not marked successful: {manifest_path}")
    if payload.get("project") != runtime.project:
        raise RuntimeError(f"Stage {stage} manifest belongs to a different project: {manifest_path}")
    expected_digest = payload.get("config_sha256")
    digest_version = int(payload.get("config_digest_version", 1))
    if expected_digest and expected_digest != _config_digest(runtime.config, digest_version=digest_version):
        raise RuntimeError(f"Stage {stage} manifest was generated from a different configuration.")

    artifacts = payload.get("artifacts") or []
    if not artifacts:
        if stage == SUMMARISING and not _config_bool(runtime.config.get("make_stats", True), default=True):
            return payload
        raise RuntimeError(f"Stage {stage} manifest contains no artifacts: {manifest_path}")
    if stage == COUNTING:
        _validate_counting_qc(runtime)
    changed = []
    for artifact in artifacts:
        path = artifact.get("path", "")
        if not _nonempty_file(path):
            changed.append(f"missing or empty: {path}")
            continue
        expected_size = artifact.get("size_bytes")
        if expected_size is not None and os.path.getsize(path) != expected_size:
            changed.append(f"size changed: {path}")
            continue
        expected_mtime = artifact.get("mtime_ns")
        if expected_mtime is not None and os.stat(path).st_mtime_ns != expected_mtime:
            changed.append(f"modified after manifest: {path}")
    if changed:
        hint = ""
        if stage in (FILTERING, MAPPING, COUNTING):
            hint = (
                " These are intermediate artifacts that are removed once the pipeline "
                "reaches the next stages. If you are resuming after a fully completed run, "
                "re-run from the Filtering stage (--stage Filtering) to regenerate them."
            )
        raise RuntimeError(
            f"Stage {stage} artifacts failed manifest validation: " + "; ".join(changed) + hint
        )

    if stage == FILTERING:
        _quickcheck_bams(runtime, [a["path"] for a in artifacts if a.get("path", "").endswith(".bam")], unmapped=True)
    elif stage == MAPPING:
        _quickcheck_bams(runtime, [a["path"] for a in artifacts if a.get("path", "").endswith(".bam")])
    elif stage == COUNTING:
        _validate_expression_bundles(runtime, full_check=True)
        _validate_required_h5ad(runtime)
        _validate_required_counting_bams(runtime)
    return payload


def validate_resume_inputs(runtime):
    """Validate inputs required to start from the configured resume stage."""
    stage = runtime.which_stage
    project = runtime.project
    out_dir = runtime.out_dir

    if stage == FILTERING:
        return
    if stage == MAPPING:
        if os.path.exists(os.path.join(stage_state_dir(out_dir), f"{FILTERING}.manifest.json")):
            validate_stage_manifest(runtime, FILTERING)
            return
        candidates = _glob_files([
            os.path.join(runtime.tmp_merge_path, f"{project}*.raw.tagged.bam"),
            os.path.join(runtime.tmp_merge_path, f"{project}*.filtered.tagged.umi.bam"),
            os.path.join(out_dir, f"{project}.filtered.tagged.umi.unmapped.bam"),
        ])
        if not candidates:
            raise RuntimeError(
                "Cannot resume from Mapping: no non-empty Filtering BAM artifacts were found. "
                "Resume from Filtering or restore the Filtering outputs."
            )
        _quickcheck_bams(runtime, candidates, unmapped=True)
    elif stage == COUNTING:
        if os.path.exists(os.path.join(stage_state_dir(out_dir), f"{MAPPING}.manifest.json")):
            validate_stage_manifest(runtime, MAPPING)
            return
        required = os.path.join(out_dir, f"{project}.filtered.tagged.umi.Aligned.out.bam")
        if not _nonempty_file(required):
            raise RuntimeError(
                f"Cannot resume from Counting: required Mapping artifact is missing or empty: {required}"
            )
        if _drop_unassigned_bc_enabled(runtime):
            unused_stats = _unused_bc_stats_path(runtime)
            if not _nonempty_file(unused_stats):
                raise RuntimeError(
                    f"Cannot resume from Counting: drop_unassigned_bc is enabled but {unused_stats} is missing or empty."
                )
        _quickcheck_bams(runtime, [required])
    elif stage == SUMMARISING:
        if os.path.exists(os.path.join(stage_state_dir(out_dir), f"{COUNTING}.manifest.json")):
            validate_stage_manifest(runtime, COUNTING)
            return
        root = expression_dir(out_dir)
        required = os.path.join(root, f"{project}.exon.umi", "matrix.mtx.gz")
        if not _nonempty_file(required):
            raise RuntimeError(
                f"Cannot resume from Summarising: required Counting artifact is missing or empty: {required}"
            )
        # Summarising reads the feature and barcode annotations as well as the
        # matrix. Validate every MEX bundle here so a partial export cannot
        # reach report generation and fail much later with an opaque error.
        bundle_dir = os.path.dirname(required)
        annotations = (
            os.path.join(bundle_dir, "features.tsv.gz"),
            os.path.join(bundle_dir, "barcodes.tsv.gz"),
        )
        if any(not _nonempty_file(path) for path in annotations):
            # Preserve the more actionable matrix-corruption error when a
            # legacy/partial run contains only a damaged matrix file.
            _validate_gzip(required, "Counting expression matrix", full_check=True)
        _validate_expression_bundles(runtime, full_check=True)
        _validate_required_h5ad(runtime)
        _validate_required_counting_bams(runtime)
        _validate_counting_qc(runtime)
