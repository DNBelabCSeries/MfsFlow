"""Fused Counting + DGE runner powered by `mfs-accel count-dge`.

Reads STAR `Aligned.out.bam` files directly in Rust, computes exon/intron
assignments, gene-body coverage, read stats, UMI clustering, and sparse MEX
matrices, and emits at most one final sorted/indexed UB-corrected BAM.
"""

import argparse
import json
import os
import subprocess
import sys
import tempfile
import time

try:
    from mfsflow.path_layout import expression_dir, load_config
except ImportError:
    from path_layout import expression_dir, load_config
from mfsflow.counting_runtime import fused_thread_settings, resolve_fused_bam_sort
from mfsflow.scripts.dge_analysis import (
    _as_bool,
    export_h5ad,
    load_barcodes,
)
from mfsflow.scripts.run_featurecounts import (
    _load_prefiltered_unused_bc_reads,
    _resolve_mfs_accel,
    coverage_sampling_fraction,
    get_bam_chromosomes,
    parse_gtf_and_create_saf,
    primary_mapped_for_coverage,
    resolve_counting_strand_modes,
    saf_paths_from_prefix,
)


def build_fused_count_dge_spec(
    config,
    umi_bam,
    internal_bam,
    out_dir,
    project,
    samtools_exec,
    threads,
    *,
    defer_coverage_supported=True,
):
    """Build the JSON spec dict for `mfs-accel count-dge`."""
    gtf_file = os.path.join(out_dir, f"{project}.final_annot.gtf")
    if not os.path.exists(gtf_file):
        ref_opts = config.get("reference", {}) or {}
        gtf_file = ref_opts.get("gtf_file") or gtf_file

    counting_opts = config.get("counting_opts", {}) or {}
    reference_opts = config.get("reference", {}) or {}
    performance_opts = config.get("performance_opts", {}) or {}

    header_bam = umi_bam if (umi_bam and os.path.exists(umi_bam)) else internal_bam
    if not header_bam or not os.path.exists(header_bam):
        raise FileNotFoundError(
            f"No STAR BAM found for fused count-dge (checked {umi_bam}, {internal_bam})"
        )

    valid_chroms = get_bam_chromosomes(header_bam, samtools_exec)
    saf_dir = expression_dir(out_dir)
    os.makedirs(saf_dir, exist_ok=True)
    saf_prefix = os.path.join(saf_dir, f"{project}")

    exon_extension_flag = _as_bool(reference_opts.get("exon_extension"), default=False)
    extension_length = int(reference_opts.get("extension_length", 0))
    buffer_length = int(reference_opts.get("buffer_length", extension_length // 2))

    gene_names = {}
    parse_gtf_and_create_saf(
        gtf_file,
        saf_prefix,
        valid_chroms,
        exon_extension=exon_extension_flag,
        extension_length=extension_length,
        buffer_length=buffer_length,
        all_gene_names=gene_names,
    )
    saf_paths = saf_paths_from_prefix(saf_prefix)

    collect_coverage = _as_bool(config.get("make_stats", True), default=True)
    read_layout = str(config.get("read_layout", "PE") or "PE").upper()
    gene_body_max_reads = int(counting_opts.get("gene_body_max_reads", 12000000) or 0)
    gene_body_sample_seed = int(counting_opts.get("gene_body_sample_seed", 42) or 42)
    umi_strand_mode, internal_strand_mode = resolve_counting_strand_modes(counting_opts)

    make_sorted_bam = _as_bool(config.get("make_sorted_bam", False), default=False)
    make_ub_bam = _as_bool(config.get("make_ub_bam", False), default=False)
    out_bam = None
    if make_sorted_bam:
        out_bam = os.path.join(
            out_dir, f"{project}.filtered.Aligned.GeneTagged.UBcorrected.sorted.bam"
        )
    elif make_ub_bam:
        out_bam = os.path.join(
            out_dir, f"{project}.filtered.Aligned.GeneTagged.UBcorrected.bam"
        )

    defer_coverage_sampling = (
        defer_coverage_supported and collect_coverage
        and gene_body_max_reads > 0 and out_bam is not None
    )

    inputs = []
    for source_label, bam_path, strand_mode in (
        ("Internal", internal_bam, internal_strand_mode),
        ("UMI", umi_bam, umi_strand_mode),
    ):
        if bam_path and os.path.exists(bam_path):
            mapped_for_cov = (
                primary_mapped_for_coverage(bam_path, samtools_exec, read_layout)
                if collect_coverage and gene_body_max_reads > 0 and not defer_coverage_sampling
                else 0
            )
            cov_fraction = coverage_sampling_fraction(mapped_for_cov, gene_body_max_reads)
            inputs.append(
                {
                    "bam": bam_path,
                    "source_label": source_label,
                    "strand_mode": strand_mode,
                    "coverage_sample_fraction": cov_fraction,
                }
            )

    if not inputs:
        raise FileNotFoundError("No non-empty STAR BAM inputs available for fused count-dge.")

    barcode_list, _ = load_barcodes(out_dir, project)
    barcodes = [b.strip() for b in barcode_list if b and b.strip()]
    genes = list(map(list, gene_names.items()))

    ham_dist = int(counting_opts.get("Ham_Dist", 0))
    count_introns = _as_bool(counting_opts.get("introns"), default=True)
    collect_global_umis = _as_bool(config.get("make_stats", True), default=True)
    fraction_overlap = float(counting_opts.get("fraction_overlap", 0) or 0)
    allow_multi_overlap = _as_bool(counting_opts.get("multi_overlap"), default=False)
    prefiltered_unused = _load_prefiltered_unused_bc_reads(out_dir, project)

    return {
        "inputs": inputs,
        "exon_saf": saf_paths["exon"],
        "intron_saf": saf_paths["intron"] if count_introns else None,
        "gtf": gtf_file if os.path.exists(gtf_file) else None,
        "gene_names_in_spec": True,
        "out_dir": out_dir,
        "project": project,
        "barcodes": barcodes,
        "genes": genes,
        "ham_dist": ham_dist,
        "count_introns": count_introns,
        "collect_global_umis": collect_global_umis,
        "collect_coverage": collect_coverage,
        "coverage_sample_seed": gene_body_sample_seed,
        "coverage_target_reads": gene_body_max_reads,
        "defer_coverage_sampling": defer_coverage_sampling,
        "read_count_unit": "read_pairs" if read_layout == "PE" else "reads",
        "read_layout": read_layout,
        "fraction_overlap": fraction_overlap,
        "allow_multi_overlap": allow_multi_overlap,
        "prefiltered_unused_bc_reads": prefiltered_unused,
        "out_bam": out_bam,
        "sort_out_bam": bool(make_sorted_bam),
        "samtools_exec": samtools_exec or "samtools",
        "tmp_root": performance_opts.get("tmp_root"),
        **fused_thread_settings(performance_opts, threads, make_sorted_bam),
    }


def main():
    parser = argparse.ArgumentParser(description="Run fused Rust Counting + DGE")
    parser.add_argument("yaml_file")
    parser.add_argument("--umi_bam", required=False, default=None)
    parser.add_argument("--internal_bam", required=False, default=None)
    parser.add_argument("--accelerator", help="Path to the selected mfs-accel executable")
    args = parser.parse_args()

    config = load_config(args.yaml_file)
    project = config["project"]
    out_dir = config["out_dir"]
    num_threads = int(config.get("num_threads", 4))
    samtools_exec = config.get("samtools_exec", "samtools")

    mfs_accel_exec = args.accelerator or _resolve_mfs_accel(config)
    if not mfs_accel_exec:
        raise RuntimeError("mfs-accel executable not found for fused_counting_dge")

    umi_bam = args.umi_bam or os.path.join(
        out_dir, f"{project}.filtered.tagged.umi.Aligned.out.bam"
    )
    internal_bam = args.internal_bam or os.path.join(
        out_dir, f"{project}.filtered.tagged.internal.Aligned.out.bam"
    )

    # Older installed builds accept unknown spec fields, so sending deferred
    # coverage to one of them would silently use a sampling fraction of one.
    help_text = subprocess.check_output([mfs_accel_exec, "count-dge", "--help"], text=True)
    spec = build_fused_count_dge_spec(
        config,
        umi_bam,
        internal_bam,
        out_dir,
        project,
        samtools_exec,
        num_threads,
        defer_coverage_supported="defer_coverage_sampling" in help_text,
    )
    for option in ("bam_sort_threads", "bam_sort_memory_mb"):
        if spec[option] is not None and option not in help_text:
            raise RuntimeError(f"Selected mfs-accel does not support performance_opts.{option}")
    if spec["sort_out_bam"]:
        sort = resolve_fused_bam_sort(spec, help_text)
        spec["bam_sort_memory_mb"] = sort["memory_mb_per_thread"]
        if "memory_source" in sort:
            if "auto_sort_limit_mb" in help_text:
                spec["auto_sort_limit_mb"] = sort["job_memory_limit_mib"]
            print(
                f"Automatic BAM sort memory: {sort['memory_mb_per_thread']} MiB per sorting thread "
                f"from a {sort['job_memory_limit_mib']} MiB job limit ({sort['memory_source']}).",
                flush=True,
            )

    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        prefix=f".{project}.count_dge_spec.",
        suffix=".json",
        dir=out_dir,
        delete=False,
    ) as handle:
        spec_path = handle.name
        json.dump(spec, handle)

    try:
        print(
            f"Running fused Rust Counting+DGE ({mfs_accel_exec}, {spec['threads']} threads)...",
            flush=True,
        )
        subprocess.check_call([mfs_accel_exec, "count-dge", "--spec", spec_path])
    finally:
        if os.path.exists(spec_path):
            os.remove(spec_path)

    if _as_bool(config.get("make_h5ad", True), default=True):
        print("Exporting combined H5AD...", flush=True)
        started = time.perf_counter()
        h5ad_path = export_h5ad(out_dir, project, config=config, fused_introns=spec["count_introns"])
        print(f"H5AD written in {time.perf_counter() - started:.2f}s: {h5ad_path}", flush=True)

    print("Fused Rust Counting + DGE finished successfully.")


if __name__ == "__main__":
    main()
