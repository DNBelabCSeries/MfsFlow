#!/usr/bin/env python3
"""
FeatureCounts execution for standalone script execution.

This module handles execution and processing of featureCounts for gene
expression quantification, including count matrix generation and
statistical analysis for single-cell RNA sequencing data.
"""

import bisect
import sys
import os
import subprocess
import csv
import shutil
import json
import collections
import glob
import hashlib
import multiprocessing
import tempfile
import time
from contextlib import ExitStack, contextmanager
from functools import lru_cache
from typing import NamedTuple

try:
    from mfsflow.path_layout import expression_dir, stats_dir, load_config
    from mfsflow.scripts.gtf import open_gtf, parse_gtf_attr
    from mfsflow.scripts.read_utils import is_pair_representative
except ImportError:
    from path_layout import expression_dir, stats_dir, load_config
    from gtf import open_gtf, parse_gtf_attr
    from read_utils import is_pair_representative

# Constants
LOG_INTERVAL_READS = 10_000_000  # Print progress every N reads
GENEBODY_BIN_SIZE = 100_000  # Bin size for gene body coverage calculation
LRU_CACHE_SIZE = 65_536  # Default LRU cache size for parsing functions
_COUNT_TAGS = {"GX", "XS", "CB"}

def check_dependencies(samtools_exec, featurecounts_exec):
    def check_one(tool, name):
        if os.path.isabs(tool) or os.path.sep in str(tool):
            if not (os.path.exists(tool) and os.access(tool, os.X_OK)):
                print(f"Error: {name} is not executable: {tool}")
                sys.exit(1)
        else:
            if shutil.which(tool) is None:
                print(f"Error: {name} is not found in PATH: {tool}")
                sys.exit(1)

    check_one(samtools_exec, "samtools")
    check_one(featurecounts_exec, "featureCounts")


def _temporary_output_path(path, suffix=".tmp"):
    """Create a unique sibling path and close its descriptor immediately."""
    directory = os.path.dirname(os.path.abspath(path)) or "."
    os.makedirs(directory, exist_ok=True)
    fd, temporary = tempfile.mkstemp(
        prefix=f".{os.path.basename(path)}.", suffix=suffix, dir=directory
    )
    os.close(fd)
    os.unlink(temporary)
    return temporary

def get_bam_chromosomes(bam_file, samtools_exec='samtools'):
    """Reads chromosome names from BAM header."""
    cmd = [samtools_exec, 'view', '-H', bam_file]
    try:
        output = subprocess.check_output(cmd, universal_newlines=True)
        chroms = set()
        for line in output.splitlines():
            if line.startswith('@SQ'):
                parts = line.split('\t')
                for part in parts:
                    if part.startswith('SN:'):
                        chroms.add(part[3:])
        return chroms
    except subprocess.CalledProcessError:
        print(f"Warning: Could not read header from {bam_file}")
        return set()


def estimate_primary_mapped_reads(bam_file, samtools_exec='samtools', read_layout='PE'):
    """Count primary mapped reads or read pairs for coverage sampling.

    This is retained as a fallback when no featureCounts summary is available.
    For PE data, primary mapped R1 records are counted directly, matching the
    zUMIs first-mate convention used by read statistics and DGE generation.
    """
    layout = str(read_layout or "").upper()
    try:
        cmd = [samtools_exec, "view", "-c", "-F", "2308"]
        if layout == "PE":
            cmd.extend(["-f", "64"])
        cmd.append(bam_file)
        output = subprocess.check_output(cmd, text=True)
        return int(str(output).strip() or 0)
    except Exception as exc:
        print(f"Warning: Could not estimate mapped read count for {bam_file}: {exc}")
        return 0


def parse_featurecounts_mapped_reads(fc_bam, read_layout="PE"):
    """Derive primary mapped read/pair count from a featureCounts summary.

    Avoids a full BAM scan: featureCounts already reports per-status counts. The
    summary path is derived from the returned BAM path (``<out_prefix>.bam`` ->
    ``<out_prefix>.counts.txt.summary``). Returns ``None`` if the summary is
    missing/unreadable so callers can fall back to ``estimate_primary_mapped_reads``.

    The summary is already fragment-oriented for paired-end input. The coverage
    loop uses primary R1 records, so no PE doubling is applied here.

    .. warning::

        This is an **approximation**, not an exact equivalent of
        ``samtools view -c -F 2308``. MfsFlow runs featureCounts with
        ``--primary``, which filters secondary alignments (FLAG 0x100) but does
        **not** filter supplementary alignments (FLAG 0x800). The coverage loop
        (:func:`should_count_read`) skips both secondary and supplementary, so
        the true denominator is smaller than what this function returns.

        **Impact**: the sampling fraction is slightly too small, so fewer reads
        are sampled for gene body coverage than the target. This affects
        coverage curve smoothness, **not** bias direction — the 5'/3' skew
        conclusion is unchanged. The default ``gene_body_max_reads`` remains
        configurable to compensate for this denominator inflation.
    """
    if not fc_bam:
        return None
    if fc_bam.endswith(".bam"):
        summary_path = fc_bam[:-4] + ".counts.txt.summary"
    else:
        summary_path = fc_bam + ".counts.txt.summary"
    if not os.path.exists(summary_path):
        return None
    totals = {}
    try:
        with open(summary_path) as fh:
            fh.readline()  # header: Status<TAB>sample
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2 or not parts[1].strip().isdigit():
                    continue
                totals[parts[0]] = int(parts[1])
    except Exception as exc:
        print(f"Warning: Could not parse featureCounts summary {summary_path}: {exc}")
        return None
    if not totals:
        return None
    total = sum(totals.values())
    unmapped = totals.get("Unassigned_Unmapped", 0)
    primary_mapped = max(0, total - unmapped)
    return primary_mapped


def primary_mapped_for_coverage(fc_bam, samtools_exec, read_layout="PE"):
    """Primary mapped read/pair count for coverage sampling, summary-first."""
    n = parse_featurecounts_mapped_reads(fc_bam, read_layout)
    if n is None:
        n = estimate_primary_mapped_reads(fc_bam, samtools_exec, read_layout)
    return n


def coverage_sampling_fraction(total_reads, target_reads):
    if not target_reads or int(target_reads) <= 0:
        return 1.0
    total_reads = int(total_reads or 0)
    if total_reads <= 0:
        return 1.0
    return min(1.0, float(target_reads) / float(total_reads))


def should_sample_for_coverage(read_name, sample_fraction, seed=42, source_label=None):
    if sample_fraction >= 1.0:
        return True
    if sample_fraction <= 0:
        return False
    key = f"{seed}|{source_label or ''}|{read_name or ''}".encode("utf-8", errors="ignore")
    value = int.from_bytes(hashlib.blake2b(key, digest_size=8).digest(), "big")
    return (value / float(1 << 64)) < sample_fraction

def load_gene_models(gtf_file):
    """
    Loads transcript-body models from GTF for RSeQC-like gene body coverage.
    For each gene, the longest transcript is selected, its exons are merged, and
    read overlaps are later projected onto 100 transcript-body bins in 5'->3'
    orientation.
    """
    print(f"Loading gene models for stats from {gtf_file}...")
    transcripts = collections.defaultdict(lambda: collections.defaultdict(list))

    if not os.path.exists(gtf_file):
        print("Warning: GTF file not found. Coverage stats will be skipped.")
        return {}

    with open_gtf(gtf_file) as f:
        for line in f:
            if line.startswith('#'): continue
            parts = line.strip().split('\t')
            if len(parts) < 9: continue
            if parts[2] != 'exon': continue

            chrom = parts[0]
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            attributes = parts[8]

            gene_id = _parse_gene_id(attributes)
            transcript_id = _parse_transcript_id(attributes) or gene_id

            if gene_id and transcript_id:
                transcripts[gene_id][(transcript_id, chrom, strand)].append((start, end + 1))

    models = {}
    interval_index = collections.defaultdict(list)
    for gene_id, tx_by_id in transcripts.items():
        best = None
        for (transcript_id, chrom, strand), intervals in tx_by_id.items():
            exons = _merge_half_open_intervals(intervals)
            length = sum(e - s for s, e in exons)
            if length < 100:
                continue
            candidate = {
                "gene_id": gene_id,
                "transcript_id": transcript_id,
                "chrom": chrom,
                "strand": strand,
                "exons": exons,
                "length": length,
            }
            candidate["exon_offsets"] = _build_exon_offsets(exons, strand)
            candidate["bin_bounds"] = _build_bin_bounds(length)
            if best is None or (length, transcript_id, chrom, strand) > (
                best["length"], best["transcript_id"], best["chrom"], best["strand"]
            ):
                best = candidate
        if best is None:
            continue

        models[gene_id] = best
        for exon_start, exon_end in best["exons"]:
            first_bin = exon_start // _GENEBODY_BIN_SIZE
            last_bin = (exon_end - 1) // _GENEBODY_BIN_SIZE
            for bin_id in range(first_bin, last_bin + 1):
                interval_index[(best["chrom"], bin_id)].append(gene_id)

    models["__index__"] = interval_index
    print(f"Loaded {len(models) - 1} gene models.")
    return models


_GENEBODY_BIN_SIZE = GENEBODY_BIN_SIZE


@lru_cache(maxsize=LRU_CACHE_SIZE)
def _parse_transcript_id(attributes):
    return parse_gtf_attr(attributes, "transcript_id")


def _merge_half_open_intervals(intervals):
    intervals = sorted(intervals)
    if not intervals:
        return []
    merged = []
    curr_start, curr_end = intervals[0]
    for next_start, next_end in intervals[1:]:
        if next_start <= curr_end:
            curr_end = max(curr_end, next_end)
        else:
            merged.append((curr_start, curr_end))
            curr_start, curr_end = next_start, next_end
    merged.append((curr_start, curr_end))
    return merged


def _build_exon_offsets(exons, strand):
    """Precompute transcript offsets used by every gene-body projection."""
    offsets = []
    offset = 0
    ordered_exons = reversed(exons) if strand == "-" else exons
    for exon_start, exon_end in ordered_exons:
        offsets.append((exon_start, exon_end, offset))
        offset += exon_end - exon_start
    return tuple(offsets)


def _build_bin_bounds(length):
    """Precompute the 100 transcript-body bin boundaries for one model."""
    return tuple(
        ((bin_idx * length) // 100, ((bin_idx + 1) * length) // 100)
        for bin_idx in range(100)
    )


@lru_cache(maxsize=LRU_CACHE_SIZE)
def _parse_gene_id(attributes):
    return parse_gtf_attr(attributes, "gene_id")


@lru_cache(maxsize=LRU_CACHE_SIZE)
def _parse_gene_name(attributes, gene_id):
    return parse_gtf_attr(attributes, "gene_name") or gene_id


def _merge_intervals(intervals):
    intervals = sorted(intervals)
    if not intervals:
        return []
    merged = []
    curr_start, curr_end = intervals[0]
    for next_start, next_end in intervals[1:]:
        if next_start <= curr_end + 1:
            curr_end = max(curr_end, next_end)
        else:
            merged.append((curr_start, curr_end))
            curr_start, curr_end = next_start, next_end
    merged.append((curr_start, curr_end))
    return merged


def _intersect_intervals(left, right):
    out = []
    i = 0
    j = 0
    left = _merge_intervals(left)
    right = _merge_intervals(right)
    while i < len(left) and j < len(right):
        start = max(left[i][0], right[j][0])
        end = min(left[i][1], right[j][1])
        if start <= end:
            out.append((start, end))
        if left[i][1] < right[j][1]:
            i += 1
        else:
            j += 1
    return out


def _make_global_gaps(intervals):
    merged = _merge_intervals(intervals)
    gaps = []
    for i in range(len(merged) - 1):
        start = merged[i][1] + 1
        end = merged[i + 1][0] - 1
        if start <= end:
            gaps.append((start, end))
    return gaps


def _disjoin_gene_bodies(genes):
    by_locus = collections.defaultdict(list)
    for gene_id, data in genes.items():
        if not data["exons"]:
            continue
        starts = [x[0] for x in data["exons"]]
        ends = [x[1] for x in data["exons"]]
        by_locus[(data["chrom"], data["strand"])].append((min(starts), max(ends), gene_id))

    unique_segments = collections.defaultdict(list)
    for (_chrom, _strand), bodies in by_locus.items():
        events = []
        for start, end, gene_id in bodies:
            events.append((start, 1, gene_id))
            events.append((end + 1, -1, gene_id))
        events.sort(key=lambda item: item[0])

        active = set()
        idx = 0
        n_events = len(events)
        while idx < n_events:
            coord = events[idx][0]
            while idx < n_events and events[idx][0] == coord:
                _, delta, gene_id = events[idx]
                if delta > 0:
                    active.add(gene_id)
                else:
                    active.discard(gene_id)
                idx += 1
            if idx < n_events and len(active) == 1:
                next_coord = events[idx][0]
                if coord <= next_coord - 1:
                    only_gene = next(iter(active))
                    unique_segments[only_gene].append((coord, next_coord - 1))
    return {gene_id: _merge_intervals(parts) for gene_id, parts in unique_segments.items()}


def _build_introns_like_r(genes):
    global_exons = collections.defaultdict(list)
    for data in genes.values():
        merged = _merge_intervals(data["exons"])
        global_exons[(data["chrom"], data["strand"])].extend(merged)

    global_gaps = {
        locus: _make_global_gaps(exons)
        for locus, exons in global_exons.items()
    }
    unique_gene_segments = _disjoin_gene_bodies(genes)

    introns = {}
    for gene_id, data in genes.items():
        locus = (data["chrom"], data["strand"])
        gaps = global_gaps.get(locus, [])
        unique_body = unique_gene_segments.get(gene_id, [])
        gene_introns = _intersect_intervals(gaps, unique_body)
        introns[gene_id] = [
            (start, end)
            for start, end in gene_introns
            if 10 < (end - start + 1) < 100000
        ]
    return introns


def parse_gtf_and_create_saf(
    gtf_file, out_prefix, valid_chroms=None, exon_extension=False,
    extension_length=0, buffer_length=0, *, all_gene_names=None,
):
    """
    Parse GTF and create a combined exon/intron SAF.

    Introns are exon gaps clipped to unique gene-body regions, approximating the
    GenomicRanges/plyranges construction used by the original workflow.
    Returns path to combined_saf, and a dictionary mapping gene_id to gene_name.
    """
    print(f"Parsing GTF: {gtf_file}...")

    genes = {}
    gene_id_to_name = {}
    gene_chromosomes = collections.defaultdict(set)

    with open_gtf(gtf_file) as f:
        for line in f:
            if line.startswith('#'): continue
            parts = line.strip().split('\t')
            if len(parts) < 9: continue

            feature_type = parts[2]
            if feature_type != 'exon':
                continue

            chrom = parts[0]
            included = not valid_chroms or chrom in valid_chroms
            if not included and all_gene_names is None:
                continue

            attributes = parts[8]

            gene_id = _parse_gene_id(attributes)
            if not gene_id:
                continue

            gene_name = _parse_gene_name(attributes, gene_id)
            if all_gene_names is not None:
                all_gene_names.setdefault(gene_id, gene_name)
            if not included:
                continue

            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]

            # Store mapping
            if gene_id not in gene_id_to_name:
                gene_id_to_name[gene_id] = gene_name

            locus = (gene_id, chrom, strand)
            gene_chromosomes[gene_id].add(chrom)
            if locus not in genes:
                genes[locus] = {'chrom': chrom, 'strand': strand, 'exons': []}

            genes[locus]['exons'].append((start, end))

    multi_chromosome = sorted(
        gene_id for gene_id, chromosomes in gene_chromosomes.items() if len(chromosomes) > 1
    )
    if multi_chromosome:
        examples = ", ".join(multi_chromosome[:10])
        print(
            f"Warning: {len(multi_chromosome)} gene ID(s) occur on multiple chromosomes "
            f"({examples}). SAF keeps loci separate and counts share the gene ID.",
            flush=True,
        )
    print(f"Loaded {len(gene_id_to_name)} genes at {len(genes)} loci. Generating Combined SAF file...")

    if exon_extension and extension_length > 0:
        print(f"Applying exon extension by {extension_length}bp with {buffer_length}bp buffer...")
        # Collect all merged exons globally by locus to find downstream/upstream gaps
        all_exons_by_strand = collections.defaultdict(list)
        for g_id, data in genes.items():
            for e_start, e_end in data['exons']:
                all_exons_by_strand[(data['chrom'], data['strand'])].append((e_start, e_end))

        all_merged_exons = {}
        all_merged_bounds = {}
        for locus, e_list in all_exons_by_strand.items():
            merged_exons = _merge_intervals(e_list)
            all_merged_exons[locus] = merged_exons
            all_merged_bounds[locus] = (
                [ge_start for ge_start, _ in merged_exons],
                [ge_end for _, ge_end in merged_exons],
            )

        for gene_id, data in genes.items():
            if not data['exons']: continue
            chrom = data['chrom']
            strand = data['strand']
            global_starts, global_ends = all_merged_bounds[(chrom, strand)]
            exons = data['exons']

            if strand == '+':
                # Find the 3' most exon (max end)
                target_idx = max(range(len(exons)), key=lambda i: exons[i][1])
                e_start, e_end = exons[target_idx]

                # Find the closest downstream exon across all genes
                ds_idx = bisect.bisect_right(global_starts, e_end)
                next_start = global_starts[ds_idx] if ds_idx < len(global_starts) else None

                if next_start is not None:
                    dist = next_start - e_end
                    if dist > extension_length + buffer_length:
                        ext = extension_length
                    elif dist <= buffer_length:
                        ext = 0
                    else:
                        ext = dist - buffer_length
                    exons[target_idx] = (e_start, e_end + ext)
                else:
                    exons[target_idx] = (e_start, e_end + extension_length)

            elif strand == '-':
                # Find the 3' most exon (min start)
                target_idx = min(range(len(exons)), key=lambda i: exons[i][0])
                e_start, e_end = exons[target_idx]

                # Find the closest upstream exon across all genes
                us_idx = bisect.bisect_left(global_ends, e_start) - 1
                prev_end = global_ends[us_idx] if us_idx >= 0 else None

                if prev_end is not None:
                    dist = e_start - prev_end
                    if dist > extension_length + buffer_length:
                        ext = extension_length
                    elif dist <= buffer_length:
                        ext = 0
                    else:
                        ext = dist - buffer_length
                    exons[target_idx] = (e_start - ext, e_end)
                else:
                    exons[target_idx] = (e_start - extension_length, e_end)

    combined_saf_path = f"{out_prefix}.combined.saf"
    exon_saf_path = f"{out_prefix}.exon.saf"
    intron_saf_path = f"{out_prefix}.intron.saf"
    introns_by_gene = _build_introns_like_r(genes)

    with open(combined_saf_path, 'w') as f_out, \
         open(exon_saf_path, 'w') as f_exon, \
         open(intron_saf_path, 'w') as f_intron:
        header = "GeneID\tChr\tStart\tEnd\tStrand\n"
        f_out.write(header)
        f_exon.write(header)
        f_intron.write(header)

        for (gene_id, chrom, strand), data in genes.items():
            merged = _merge_intervals(data['exons'])

            # Write Exons
            for start, end in merged:
                line = f"{gene_id}\t{chrom}\t{start}\t{end}\t{strand}\n"
                f_out.write(line)
                f_exon.write(line)

            for intron_start, intron_end in introns_by_gene.get((gene_id, chrom, strand), []):
                line = f"{gene_id}__INTRON__\t{chrom}\t{intron_start}\t{intron_end}\t{strand}\n"
                f_out.write(line)
                f_intron.write(line)

    return combined_saf_path, gene_id_to_name


def saf_paths_from_prefix(out_prefix):
    return {
        "combined": f"{out_prefix}.combined.saf",
        "exon": f"{out_prefix}.exon.saf",
        "intron": f"{out_prefix}.intron.saf",
    }

def build_featurecounts_cmd(
    featurecounts_exec,
    input_bam,
    saf_file,
    output_counts,
    threads,
    strand_mode,
    read_layout,
    fraction_overlap=0,
    allow_multi_overlap=False,
    tmp_dir=None,
):
    layout = str(read_layout or "PE").upper()
    cmd = [
        featurecounts_exec,
        '-M',
        '-a', saf_file,
        '-F', 'SAF',
        '-o', output_counts,
        '-T', str(max(1, int(threads))),
        '-R', 'BAM',
        '-s', str(strand_mode),
        '--primary',
        '-Q', '0'
    ]
    if layout == "PE":
        # Subread >=2.0 separates declaring PE input (-p) from counting one
        # fragment per pair (--countReadPairs). Keep both explicit so the
        # featureCounts summary and assignment tags use pair-level semantics.
        cmd.extend(['-p', '--countReadPairs', '-C'])
    if allow_multi_overlap:
        cmd.append('-O')
    if float(fraction_overlap) > 0:
        cmd.extend(['--fracOverlap', str(fraction_overlap)])
    if tmp_dir:
        cmd.extend(['--tmpDir', str(tmp_dir)])
    cmd.extend(['--largestOverlap', input_bam])
    return cmd

def run_featurecounts_cmd(
    featurecounts_exec,
    input_bam,
    saf_file,
    out_prefix,
    threads,
    strand_mode,
    feature_type,
    read_layout="PE",
    fraction_overlap=0,
    allow_multi_overlap=False,
    tmp_dir=None,
):
    """
    Runs featureCounts with optimized temporary file handling.
    """
    threads = max(1, int(threads))
    print(f"Running featureCounts for {feature_type} (Strand: {strand_mode}, Layout: {read_layout}, Threads: {threads})...")
    started = time.perf_counter()
    output_counts = f"{out_prefix}.counts.txt"

    cmd = build_featurecounts_cmd(
        featurecounts_exec,
        input_bam,
        saf_file,
        output_counts,
        threads,
        strand_mode,
        read_layout,
        fraction_overlap=fraction_overlap,
        allow_multi_overlap=allow_multi_overlap,
        tmp_dir=tmp_dir,
    )

    subprocess.check_call(cmd)

    # Keep the .summary file (used by parse_featurecounts_mapped_reads to avoid
    # a redundant full BAM scan); remove the per-feature counts matrix only.
    if os.path.exists(output_counts):
        os.remove(output_counts)

    generated_bam = f"{input_bam}.featureCounts.bam"
    if not os.path.exists(generated_bam):
        raise FileNotFoundError(f"featureCounts did not generate {generated_bam}")

    target_bam = f"{out_prefix}.bam"
    os.rename(generated_bam, target_bam)
    print(f"featureCounts timing: {feature_type} ({time.perf_counter() - started:.2f}s)", flush=True)

    return target_bam


def run_featurecounts_r_order(
    featurecounts_exec,
    input_bam,
    exon_saf,
    intron_saf,
    out_prefix,
    threads,
    strand_mode,
    source_label,
    read_layout="PE",
    count_introns=True,
    fraction_overlap=0,
    allow_multi_overlap=False,
    tmp_dir=None,
):
    """
    Run featureCounts in R-order mode with optimized file handling.

    Uses a single featureCounts pass with combined SAF when possible,
    or falls back to two-pass with minimal intermediate files.
    """
    if not count_introns:
        return run_featurecounts_cmd(
            featurecounts_exec, input_bam, exon_saf, f"{out_prefix}.exon",
            threads, strand_mode, f"{source_label}_Exon",
            read_layout=read_layout, fraction_overlap=fraction_overlap,
            allow_multi_overlap=allow_multi_overlap, tmp_dir=tmp_dir,
        )

    exon_bam = run_featurecounts_cmd(
        featurecounts_exec, input_bam, exon_saf, f"{out_prefix}.exon",
        threads, strand_mode, f"{source_label}_Exon",
        read_layout=read_layout, fraction_overlap=fraction_overlap,
        allow_multi_overlap=allow_multi_overlap, tmp_dir=tmp_dir,
    )

    exon_assignments = _collect_exon_assignments(exon_bam, threads)

    intron_bam = run_featurecounts_cmd(
        featurecounts_exec, exon_bam, intron_saf, f"{out_prefix}.intron",
        threads, strand_mode, f"{source_label}_Intron",
        read_layout=read_layout, fraction_overlap=fraction_overlap,
        allow_multi_overlap=allow_multi_overlap, tmp_dir=tmp_dir,
    )

    if exon_assignments:
        _restore_exon_priority(intron_bam, exon_assignments, threads)

    _cleanup_intermediate(exon_bam)
    return intron_bam


def _collect_exon_assignments(bam_path, threads):
    """Collect read names with exon assignments from featureCounts output."""
    exon_map = {}
    try:
        import pysam
        with pysam.AlignmentFile(bam_path, "rb", threads=int(threads)) as bam:
            for read in bam:
                xt_tags = [v for t, v in read.get_tags() if t == "XT"]
                for xt_val in xt_tags:
                    if xt_val and "__INTRON__" not in xt_val:
                        exon_map[read.query_name] = xt_val
                        break
    except ImportError:
        pass
    return exon_map


def _restore_exon_priority(bam_path, exon_assignments, threads):
    """Restore exon XT tags for reads that were assigned to exons in the first pass."""
    try:
        import pysam
        tmp_bam = bam_path + ".tmp"
        with pysam.AlignmentFile(bam_path, "rb", threads=int(threads)) as infile:
            with pysam.AlignmentFile(tmp_bam, "wb", template=infile, threads=int(threads)) as outfile:
                for read in infile:
                    if read.query_name in exon_assignments:
                        read.set_tag("XT", exon_assignments[read.query_name])
                    outfile.write(read)
        os.replace(tmp_bam, bam_path)
    except ImportError:
        pass


def _cleanup_intermediate(path):
    """Remove intermediate file if it exists."""
    if path and os.path.exists(path):
        try:
            os.remove(path)
        except OSError:
            pass


def _cleanup_featurecounts_temp(input_bam):
    """Clean up featureCounts temporary files for a given input BAM."""
    if not input_bam:
        return
    patterns = [
        f"{input_bam}.featureCounts.bam",
        f"{input_bam}.featureCounts.bam.tmp",
    ]
    for pattern in patterns:
        for path in glob.glob(pattern):
            if os.path.exists(path):
                try:
                    os.remove(path)
                except OSError:
                    pass


def cleanup_featurecounts_intermediates(input_bams):
    for input_bam in input_bams:
        if not input_bam:
            continue
        for path in glob.glob(f"{input_bam}.fc*"):
            if os.path.exists(path):
                os.remove(path)


_INTRON_BIN_SIZE = 100000


def load_saf_interval_index(saf_file):
    index = collections.defaultdict(list)
    if not saf_file or not os.path.exists(saf_file):
        return {}, {}
    with open(saf_file, "r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            gene_id = str(row.get("GeneID") or "").strip()
            chrom = str(row.get("Chr") or "").strip()
            strand = str(row.get("Strand") or ".").strip() or "."
            if not gene_id or not chrom:
                continue
            if "__INTRON__" in gene_id:
                gene_id = gene_id.split("__INTRON__")[0]
            try:
                start = int(row["Start"]) - 1
                end = int(row["End"])
            except Exception:
                continue
            if start < end:
                first_bin = start // _INTRON_BIN_SIZE
                last_bin = (end - 1) // _INTRON_BIN_SIZE
                for bin_id in range(first_bin, last_bin + 1):
                    index[(chrom, strand, bin_id)].append((start, end, gene_id))

    for key in list(index.keys()):
        index[key] = sorted(set(index[key]))
    return dict(index), {}


def resolve_counting_strand_modes(counting_opts):
    def _coerce(value, default):
        try:
            ivalue = int(value)
        except Exception:
            ivalue = default
        return ivalue if ivalue in (0, 1, 2) else default

    umi_mode = _coerce(counting_opts.get("strand", 1), 1)
    internal_mode = _coerce(counting_opts.get("internal_strand", 0), 0)
    return umi_mode, internal_mode


def should_count_read(read_obj):
    if isinstance(read_obj, str):
        parts = read_obj.split('\t')
        if len(parts) <= 1:
            return False
        flag = int(parts[1])
        return (flag & 0x900) == 0
    return not (read_obj.is_secondary or read_obj.is_supplementary)


READ_CATEGORIES = {"Exon", "Intron", "Intergenic", "Ambiguity", "Unmapped"}


def normalize_read_category(category):
    return category if category in READ_CATEGORIES else "Other_Unassigned"


def update_read_stats(read_stats, read_obj, category, source_label, cb_value=None):
    """Update one primary representative's per-barcode read statistics."""
    if not should_count_read(read_obj):
        return

    category = normalize_read_category(category)
    if isinstance(read_obj, str):
        bc = None
        cb_idx = read_obj.find("CB:Z:")
        if cb_idx != -1:
            end_cb = read_obj.find('\t', cb_idx)
            if end_cb == -1:
                end_cb = len(read_obj)
            bc = read_obj[cb_idx + 5:end_cb].strip()
    else:
        bc = cb_value
        if bc is None:
            try:
                bc = read_obj.get_tag("CB")
            except KeyError:
                pass

    if not bc:
        read_stats["__NO_CB__"]["Unused BC"] += 1
        return

    read_stats[bc][category] += 1
    if source_label == 'UMI':
        read_stats[bc]['UMI_Reads'] += 1
    elif source_label == 'Internal':
        read_stats[bc]['Internal_Reads'] += 1


def _candidate_introns(chrom, strand_mode, is_reverse, intron_index):
    if strand_mode == 1:
        strands = ["-" if is_reverse else "+"]
    elif strand_mode == 2:
        strands = ["+" if is_reverse else "-"]
    else:
        strands = ["+", "-", "."]
    return [(chrom, strand) for strand in strands]


def _effective_intron_is_reverse(read):
    """Flip R2 strand orientation for paired-end reads to match fragment strand."""
    is_rev = bool(getattr(read, "is_reverse", False))
    if getattr(read, "is_paired", False) and getattr(read, "is_read2", False):
        return not is_rev
    return is_rev


class _IntronMate(NamedTuple):
    key: tuple
    chrom: str
    read2: bool
    effective_reverse: bool
    unmapped: bool
    blocks: list
    status: str


def _sam_tag(fields, tag):
    prefix = tag + ":Z:"
    return next((f[len(prefix):] for f in fields[11:] if f.startswith(prefix)), None)


def _intron_mate(record):
    """Extract evidence only for primary, mapped pairs eligible for hybrid rescue."""
    if isinstance(record, str):
        if record.startswith("@"):
            return None
        fields = record.rstrip().split("\t")
        flag = int(fields[1])
    else:
        flag = record.flag
    if not flag & 1 or (flag & 0x900) or (flag & 0x0c) == 0x0c or flag & 0xc0 not in (0x40, 0x80):
        return None
    unmapped = bool(flag & 0x4)
    read2 = bool(flag & 0x80)
    effective_reverse = bool(flag & 0x10) ^ read2
    if isinstance(record, str):
        status = _sam_tag(fields, "XS")
        if status not in ("Unassigned_NoFeatures", "Unassigned_Ambiguity") or _sam_tag(fields, "XT"):
            return None
        name, chrom = fields[0], fields[2]
        group = _sam_tag(fields, "RG")
        blocks = [] if unmapped else _sam_blocks(int(fields[3]), fields[5])
    else:
        status = record.get_tag("XS") if record.has_tag("XS") else None
        if status not in ("Unassigned_NoFeatures", "Unassigned_Ambiguity") or record.has_tag("XT"):
            return None
        name, chrom = record.query_name, record.reference_name
        group = record.get_tag("RG") if record.has_tag("RG") else None
        blocks = [] if unmapped else record.get_blocks()
    return _IntronMate((name, group), chrom, read2, effective_reverse, unmapped, blocks, status)


def _intron_pairs(records):
    """Yield adjacent mates together, preserving input order including non-candidates."""
    records = iter(records)
    current = next(records, None)
    mate = _intron_mate(current) if current is not None else None
    while current is not None:
        if mate is not None:
            following = next(records, None)
            other = _intron_mate(following) if following is not None else None
            if (
                other is None
                or other.key != mate.key
                or other.read2 == mate.read2
                or (not mate.unmapped and not other.unmapped and other.chrom != mate.chrom)
            ):
                yield current, mate, None, None
                current, mate = following, other
                continue
            yield current, mate, following, other
        else:
            yield current, None, None, None
        current = next(records, None)
        mate = _intron_mate(current) if current is not None else None


def _fragment_introns(records, reopen, strand_mode, index, starts):
    if not index:
        for record in records:
            yield record, None
        return

    def assign(first, second):
        r1, r2 = (second, first) if first.read2 else (first, second)
        mapped = r1 if not r1.unmapped else r2
        if mapped.unmapped:
            gene, category = None, "Intergenic"
        else:
            # Project the union so bases sequenced by both ends contribute once.
            blocks = _merge_half_open_intervals(first.blocks + second.blocks)
            gene, category = _best_intron_assignment(
                mapped.chrom, blocks, strand_mode, mapped.effective_reverse, index, starts
            )
        if not gene and "Unassigned_Ambiguity" in (first.status, second.status):
            category = "Ambiguity"
        return gene, category

    displaced = None
    for record, mate, following, other in _intron_pairs(records):
        result = None
        if other is not None:
            result = assign(mate, other)
        elif mate is not None:
            # FC output normally places mates together. Only reopen when a
            # separated mate is possible; store decisions for displaced pairs.
            if displaced is None:
                displaced, pending = {}, {}
                for _, candidate, _, adjacent in _intron_pairs(reopen()):
                    if candidate is None or adjacent is not None:
                        continue
                    key, read2 = candidate.key, candidate.read2
                    partner = pending.pop((key, not read2), None)
                    if partner is None:
                        pending[key, read2] = candidate
                    elif partner.unmapped or candidate.unmapped or partner.chrom == candidate.chrom:
                        displaced[key] = assign(partner, candidate)
            result = displaced.get(mate.key)
        yield record, result
        if following is not None:
            yield following, result


def _best_intron_assignment(chrom, blocks, strand_mode, is_reverse, intron_index, intron_starts):
    if not blocks:
        return None, "Intergenic"

    overlaps = {}
    candidate_strands = _candidate_introns(chrom, strand_mode, is_reverse, intron_index)
    if len(blocks) == 1:
        block_start, block_end = blocks[0]
        first_bin = block_start // _INTRON_BIN_SIZE
        last_bin = (block_end - 1) // _INTRON_BIN_SIZE
        if first_bin == last_bin:
            seen = None
            for chrom_name, strand_name in candidate_strands:
                entries = intron_index.get((chrom_name, strand_name, first_bin), ())
                if len(entries) > 1 and seen is None:
                    seen = set()
                for intron_start, intron_end, gene_id in entries:
                    if seen is not None:
                        interval_key = (chrom_name, strand_name, intron_start, intron_end, gene_id)
                        if interval_key in seen:
                            continue
                        seen.add(interval_key)
                    ov = min(block_end, intron_end) - max(block_start, intron_start)
                    if ov > 0:
                        overlaps[gene_id] = overlaps.get(gene_id, 0) + ov
        else:
            seen = set()
            for chrom_name, strand_name in candidate_strands:
                for bin_id in range(first_bin, last_bin + 1):
                    for intron_start, intron_end, gene_id in intron_index.get((chrom_name, strand_name, bin_id), ()):
                        interval_key = (chrom_name, strand_name, intron_start, intron_end, gene_id)
                        if interval_key in seen:
                            continue
                        seen.add(interval_key)
                        ov = min(block_end, intron_end) - max(block_start, intron_start)
                        if ov > 0:
                            overlaps[gene_id] = overlaps.get(gene_id, 0) + ov
    else:
        seen = set()
        for chrom_name, strand_name in candidate_strands:
            for block_start, block_end in blocks:
                first_bin = block_start // _INTRON_BIN_SIZE
                last_bin = (block_end - 1) // _INTRON_BIN_SIZE
                for bin_id in range(first_bin, last_bin + 1):
                    for intron_start, intron_end, gene_id in intron_index.get((chrom_name, strand_name, bin_id), ()):
                        interval_key = (chrom_name, strand_name, intron_start, intron_end, gene_id, block_start, block_end)
                        if interval_key in seen:
                            continue
                        seen.add(interval_key)
                        ov = min(block_end, intron_end) - max(block_start, intron_start)
                        if ov > 0:
                            overlaps[gene_id] = overlaps.get(gene_id, 0) + ov

    if not overlaps:
        return None, "Intergenic"
    if len(overlaps) == 1:
        return next(iter(overlaps)), "Intron"
    ranked = sorted(overlaps.items(), key=lambda item: (-item[1], item[0]))
    if ranked[0][1] == ranked[1][1]:
        return None, "Ambiguity"
    return ranked[0][0], "Intron"


def _sam_blocks(pos_1based, cigar):
    blocks = []
    if not cigar or cigar == "*":
        return blocks
    curr_pos = int(pos_1based) - 1
    num = 0
    for ch in cigar:
        if ch.isdigit():
            num = num * 10 + int(ch)
            continue
        if ch in "M=X":
            blocks.append((curr_pos, curr_pos + num))
            curr_pos += num
        elif ch in "DN":
            curr_pos += num
        elif ch in "ISH":
            pass
        num = 0
    return blocks


def _pysam_blocks_1based_half_open(read_obj):
    """Convert pysam 0-based half-open blocks to 1-based half-open blocks."""
    return [(start + 1, end + 1) for start, end in read_obj.get_blocks()]


def _sam_line_blocks_1based_half_open(parts):
    pos = int(parts[3])
    cigar = parts[5]
    blocks = []
    curr_pos = pos
    num = 0
    for ch in cigar:
        if ch.isdigit():
            num = num * 10 + int(ch)
        else:
            if ch in "M=X":
                blocks.append((curr_pos, curr_pos + num))
                curr_pos += num
            elif ch in "DN":
                curr_pos += num
            elif ch in "SH":
                pass
            num = 0
    return blocks


def _candidate_gene_body_models(chrom, blocks, gene_models):
    index = gene_models.get("__index__", {})
    candidate_ids = set()
    for block_start, block_end in blocks:
        first_bin = block_start // _GENEBODY_BIN_SIZE
        last_bin = (block_end - 1) // _GENEBODY_BIN_SIZE
        for bin_id in range(first_bin, last_bin + 1):
            candidate_ids.update(index.get((chrom, bin_id), ()))
    return [gene_models[gene_id] for gene_id in candidate_ids if gene_id in gene_models]


def _project_blocks_to_gene_body(model, blocks):
    increments = [0.0] * 100
    total_overlap = 0
    length = model["length"]

    exon_offsets = model.get("exon_offsets")
    if exon_offsets is None:
        # Keep the helper compatible with callers constructing a model by
        # hand, while production models use the precomputed tuple.
        exon_offsets = _build_exon_offsets(model["exons"], model["strand"])

    for block_start, block_end in blocks:
        for exon_start, exon_end, exon_offset in exon_offsets:
            ov_start = max(block_start, exon_start)
            ov_end = min(block_end, exon_end)
            if ov_end <= ov_start:
                continue

            if model["strand"] == "-":
                tx_start = exon_offset + (exon_end - ov_end)
                tx_end = exon_offset + (exon_end - ov_start)
            else:
                tx_start = exon_offset + (ov_start - exon_start)
                tx_end = exon_offset + (ov_end - exon_start)

            total_overlap += ov_end - ov_start
            _add_transcript_interval_to_bins(
                tx_start,
                tx_end,
                length,
                increments,
                model.get("bin_bounds"),
            )

    return total_overlap, increments


def _add_transcript_interval_to_bins(tx_start, tx_end, length, increments, bin_bounds=None):
    if tx_end <= tx_start:
        return
    first_bin = min(99, (tx_start * 100) // length)
    last_bin = min(99, ((tx_end - 1) * 100) // length)
    for bin_idx in range(first_bin, last_bin + 1):
        if bin_bounds is None:
            bin_start = (bin_idx * length) // 100
            bin_end = ((bin_idx + 1) * length) // 100
        else:
            bin_start, bin_end = bin_bounds[bin_idx]
        if bin_end <= bin_start:
            continue
        overlap = min(tx_end, bin_end) - max(tx_start, bin_start)
        if overlap > 0:
            increments[bin_idx] += overlap / float(bin_end - bin_start)

@contextmanager
def _samtools_postprocess_pipe(cmd_in, out_bam, threads):
    temporary = _temporary_output_path(out_bam, suffix=".tmp.bam")
    cmd_out = [cmd_in[0], "view", "-b", "-@", str(threads), "-o", temporary, "-"]
    options = {"text": True, "bufsize": 64 * 1024 * 1024}
    try:
        with subprocess.Popen(cmd_in, stdout=subprocess.PIPE, **options) as reader:
            with subprocess.Popen(cmd_out, stdin=subprocess.PIPE, **options) as writer:
                try:
                    yield reader.stdout, writer.stdin
                    writer.stdin.close()
                except BrokenPipeError:
                    # Reap both children before reporting the failing command.
                    if writer.wait() == 0:
                        raise
        if writer.returncode:
            raise subprocess.CalledProcessError(writer.returncode, cmd_out)
        if reader.returncode:
            raise subprocess.CalledProcessError(reader.returncode, cmd_in)
        os.replace(temporary, out_bam)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def _choose_assignment_from_xt(xt_values):
    exon_gene = None
    intron_gene = None
    for xt_val in xt_values:
        if not xt_val:
            continue
        for raw_token in str(xt_val).split(","):
            token = raw_token.strip()
            if not token:
                continue
            if "__INTRON__" in token:
                if intron_gene is None:
                    prefix = token.split("__INTRON__", 1)[0]
                    if prefix:
                        intron_gene = prefix
            elif exon_gene is None:
                exon_gene = token
    if exon_gene:
        return exon_gene, "E", "Exon"
    if intron_gene:
        return intron_gene, "N", "Intron"
    return None, None, None


def process_bam_and_calculate_stats(
    input_bam,
    out_bam,
    samtools_exec,
    threads=4,
    gene_map=None,
    source_label=None,
    gene_models=None,
    collect_coverage=True,
    output_handle=None,
    intron_index=None,
    intron_starts=None,
    strand_mode=0,
    coverage_sample_fraction=1.0,
    coverage_sample_seed=42,
):
    """
    Processes a single BAM from Combined SAF featureCounts.
    Parses XT tag to distinguish Exon (GeneID) vs Intron (GeneID__INTRON__).
    Adds RE:Z:E/N/I tag.
    Adds GN:Z:GeneName tag.
    Calculates Stats on the fly.
    """
    target_desc = "shared output handle" if output_handle is not None else out_bam
    started = time.perf_counter()
    print(f"Processing BAM {input_bam} -> {target_desc} (Source: {source_label}, Threads: {threads})...")

    read_stats = collections.defaultdict(lambda: collections.defaultdict(int))
    cov_arr = [0] * 100
    cov_count = 0
    intron_index = intron_index or {}
    intron_starts = intron_starts or {}

    cov_prefix = f"{coverage_sample_seed}|{source_label or ''}|".encode("utf-8", errors="ignore")
    cov_sample_all = coverage_sample_fraction >= 1.0
    cov_sample_none = coverage_sample_fraction <= 0.0

    def _sample_cov(read_name):
        if cov_sample_all:
            return True
        if cov_sample_none:
            return False
        key = cov_prefix + (read_name or "").encode("utf-8", errors="ignore")
        value = int.from_bytes(hashlib.blake2b(key, digest_size=8).digest(), "big")
        return (value / float(1 << 64)) < coverage_sample_fraction

    def update_coverage(read_obj, gene_models, cov_arr):
        if not collect_coverage or not gene_models: return False
        if isinstance(read_obj, str):
            if not should_count_read(read_obj):
                return False
            parts = read_obj.split('\t')
            if len(parts) < 6 or parts[2] == "*" or parts[5] == "*":
                return False
            if not _sample_cov(parts[0]):
                return False
            chrom = parts[2]
            blocks = _sam_line_blocks_1based_half_open(parts)
        else:
            if not should_count_read(read_obj) or read_obj.is_unmapped:
                return False
            if not _sample_cov(read_obj.query_name):
                return False
            chrom = read_obj.reference_name
            blocks = _pysam_blocks_1based_half_open(read_obj)

        if not blocks: return False

        candidates = _candidate_gene_body_models(chrom, blocks, gene_models)
        if not candidates:
            return False

        ranked = []
        for model in candidates:
            overlap, increments = _project_blocks_to_gene_body(model, blocks)
            if overlap > 0:
                ranked.append((overlap, model["gene_id"], increments))
        if not ranked:
            return False

        ranked.sort(key=lambda item: (-item[0], item[1]))
        if len(ranked) > 1 and ranked[0][0] == ranked[1][0]:
            return False

        for i, value in enumerate(ranked[0][2]):
            cov_arr[i] += value
        return True

    # Try pysam
    try:
        import pysam
        print("Using pysam for BAM processing...")

        # Input is likely name sorted from featureCounts
        with pysam.AlignmentFile(input_bam, "rb", threads=int(threads)) as f_in:
            if output_handle is None:
                try:
                    f_out_ctx = pysam.AlignmentFile(
                        out_bam, "wb", template=f_in, threads=int(threads), format_options=[b"level=1"]
                    )
                except (TypeError, ValueError):
                    f_out_ctx = pysam.AlignmentFile(out_bam, "wb", template=f_in, threads=int(threads))
            else:
                f_out_ctx = None
            f_out = output_handle if output_handle is not None else f_out_ctx
            try:
                count = 0
                def reopen_bam():
                    with pysam.AlignmentFile(input_bam, "rb") as fresh:
                        yield from fresh

                for read, fragment in _fragment_introns(
                    f_in, reopen_bam, strand_mode, intron_index, intron_starts
                ):
                    count += 1
                    if count % LOG_INTERVAL_READS == 0: print(f"Processed {count} reads...", end='\r')

                    category = "Intergenic"
                    final_read = read

                    try:
                        xt_val = read.get_tag("XT")
                    except KeyError:
                        xt_values = ()
                    else:
                        if not xt_val or "__INTRON__" in xt_val:
                            xt_values = [v for t, v in read.get_tags() if t == "XT"]
                        else:
                            xt_values = (xt_val,)

                    gene_id, re_tag, assigned_category = _choose_assignment_from_xt(xt_values)
                    try:
                        cb_val = read.get_tag("CB")
                    except KeyError:
                        cb_val = None

                    if gene_id:
                        final_gene_id = gene_id
                        final_read.set_tag('GX', gene_id)
                        final_read.set_tag('RE', re_tag)
                        category = assigned_category

                    else:
                        try:
                            final_gene_id = read.get_tag("GX")
                        except KeyError:
                            final_gene_id = None
                        # Unassigned
                        status = "Unassigned"
                        try:
                            xs_val = read.get_tag("XS")
                        except KeyError:
                            xs_val = None
                        if xs_val is not None:
                            if "Unassigned_" in xs_val:
                                status = xs_val.replace("Unassigned_", "")
                            elif xs_val == "Assigned":
                                 pass

                        if status in {"NoFeatures", "Ambiguity"}:
                             intron_gene, intron_category = fragment or (_best_intron_assignment(
                                 final_read.reference_name,
                                 final_read.get_blocks(),
                                 strand_mode,
                                 _effective_intron_is_reverse(final_read),
                                 intron_index,
                                 intron_starts,
                             ) if intron_index and not final_read.is_unmapped else (None, "Intergenic"))
                             if intron_gene:
                                 final_read.set_tag('GX', intron_gene)
                                 final_read.set_tag('RE', 'N')
                                 final_gene_id = intron_gene
                                 category = "Intron"
                             elif intron_category == "Ambiguity":
                                 category = "Ambiguity"
                             else:
                                 if status == "Ambiguity":
                                     category = "Ambiguity"
                                 else:
                                     final_read.set_tag('RE', 'I')
                                     category = "Intergenic"
                        elif read.is_unmapped:
                             category = "Unmapped"
                        else:
                             category = normalize_read_category(status)

                    if source_label:
                        final_read.set_tag('SR', source_label)

                    if final_gene_id and gene_map:
                        g_name = gene_map.get(final_gene_id, final_gene_id)
                        final_read.set_tag('GN', g_name)

                    # Count primary R1 for PE, matching zUMIs. Both mates are
                    # still written to the output BAM unchanged.
                    if is_pair_representative(final_read):
                        update_read_stats(
                            read_stats,
                            final_read,
                            category,
                            source_label,
                            cb_val,
                        )
                        if collect_coverage and update_coverage(final_read, gene_models, cov_arr):
                            cov_count += 1

                    f_out.write(final_read)
            finally:
                if f_out_ctx is not None:
                    f_out_ctx.close()

        print(
            f"\nProcessing complete (via pysam; {source_label}; "
            f"{time.perf_counter() - started:.2f}s).",
            flush=True,
        )
        return read_stats, cov_arr, cov_count

    except ImportError:
        print("pysam not found. Falling back to samtools pipe method...")

    # Fallback to samtools pipe
    if output_handle is not None:
        raise RuntimeError("Shared BAM output handle requires pysam support.")
    cmd_in = [samtools_exec, "view", "-h", "-@", str(threads), input_bam]
    with _samtools_postprocess_pipe(cmd_in, out_bam, threads) as (sam_input, sam_output):
        count = 0
        def reopen_sam():
            with subprocess.Popen(cmd_in, stdout=subprocess.PIPE, text=True) as fresh:
                yield from fresh.stdout
                if fresh.wait():
                    raise RuntimeError("samtools view failed while locating separated mates")

        for line, fragment in _fragment_introns(
            sam_input, reopen_sam, strand_mode, intron_index, intron_starts
        ):
            if line.startswith('@'):
                sam_output.write(line)
                continue

            count += 1
            if count % LOG_INTERVAL_READS == 0: print(f"Processed {count} reads...", end='\r')

            final_line = None
            category = "Intergenic"

            fields = line.rstrip().split('\t')
            xt_values = [field[5:] for field in fields[11:] if field.startswith('XT:Z:')]
            gene_id, re_tag, assigned_category = _choose_assignment_from_xt(xt_values)

            if gene_id:
                final_line = line.rstrip() + f"\tGX:Z:{gene_id}\tRE:Z:{re_tag}"
                category = assigned_category
            else:
                # Unassigned
                reason = None
                xs_pos = line.find('XS:Z:')
                if xs_pos != -1:
                    xs_end = line.find('\t', xs_pos)
                    reason = line[xs_pos+5 : xs_end] if xs_end != -1 else line[xs_pos+5:].rstrip()

                if reason and "Unassigned_" in reason:
                    status = reason.replace("Unassigned_", "")
                    if status in {"NoFeatures", "Ambiguity"}:
                        parts = line.rstrip().split('\t')
                        flag = int(parts[1])
                        blocks = _sam_blocks(int(parts[3]), parts[5])
                        intron_gene, intron_category = fragment or (_best_intron_assignment(
                            parts[2],
                            blocks,
                            strand_mode,
                            bool(flag & 0x10) ^ bool(flag & 1 and flag & 0x80),
                            intron_index,
                            intron_starts,
                        ) if intron_index and not (flag & 0x4) else (None, "Intergenic"))
                        if intron_gene:
                            final_line = line.rstrip() + f"\tGX:Z:{intron_gene}\tRE:Z:N"
                            category = "Intron"
                        elif intron_category == "Ambiguity":
                            final_line = line.rstrip()
                            category = "Ambiguity"
                        else:
                            if status == "Ambiguity":
                                final_line = line.rstrip()
                                category = "Ambiguity"
                            else:
                                final_line = line.rstrip() + "\tRE:Z:I"
                                category = "Intergenic"
                    else:
                        final_line = line.rstrip()
                        category = normalize_read_category(status)
                else:
                    # Check unmapped flag
                    parts = line.split('\t')
                    flag = int(parts[1])
                    if not (flag & 0x4):
                         final_line = line.rstrip() + "\tRE:Z:I"
                         category = "Intergenic"
                    else:
                         final_line = line.rstrip()
                         category = "Unmapped"

            if source_label:
                final_line += f"\tSR:Z:{source_label}"

            # GN Tag
            if gene_map and ('GX:Z:' in final_line):
                start_gx = final_line.find('GX:Z:') + 5
                end_gx = final_line.find('\t', start_gx)
                gene_id = final_line[start_gx:] if end_gx == -1 else final_line[start_gx:end_gx]

                gene_name = gene_map.get(gene_id, gene_id)
                final_line += f"\tGN:Z:{gene_name}"

            # Count primary R1 for PE, matching zUMIs. Both mates are still
            # written to the output BAM unchanged.
            if is_pair_representative(final_line):
                update_read_stats(read_stats, final_line, category, source_label)
                if collect_coverage and update_coverage(final_line, gene_models, cov_arr):
                    cov_count += 1

            sam_output.write(final_line + "\n")

    print(
        f"\nProcessing complete ({source_label}; {time.perf_counter() - started:.2f}s).",
        flush=True,
    )
    return read_stats, cov_arr, cov_count


def _config_bool(value, default=False):
    """Parse YAML-compatible boolean values without treating "no" as true."""
    if value is None:
        return default
    if isinstance(value, str):
        return value.strip().lower() in {"1", "true", "yes", "y", "on"}
    return bool(value)


def _parallel_postprocess_supported():
    """Return whether FC-BAM workers can share read-only indexes via fork."""
    try:
        return "fork" in multiprocessing.get_all_start_methods()
    except (AttributeError, RuntimeError):
        return False


def _postprocess_fc_bam_worker(
    input_bam,
    output_bam,
    result_json,
    samtools_exec,
    io_threads,
    gene_map,
    source_label,
    gene_models,
    collect_coverage,
    intron_index,
    intron_starts,
    strand_mode,
    coverage_sample_fraction,
    coverage_sample_seed,
):
    """Process one independent FC-BAM and publish its compact statistics."""
    try:
        read_stats, coverage, coverage_reads = process_bam_and_calculate_stats(
            input_bam,
            output_bam,
            samtools_exec,
            io_threads,
            gene_map,
            source_label=source_label,
            gene_models=gene_models,
            collect_coverage=collect_coverage,
            intron_index=intron_index,
            intron_starts=intron_starts,
            strand_mode=strand_mode,
            coverage_sample_fraction=coverage_sample_fraction,
            coverage_sample_seed=coverage_sample_seed,
        )
        with open(result_json, "w", encoding="utf-8") as handle:
            json.dump(
                {
                    "read_stats": read_stats,
                    "coverage": coverage,
                    "coverage_reads": coverage_reads,
                },
                handle,
            )
    except BaseException:
        for path in (output_bam, result_json):
            if os.path.exists(path):
                os.remove(path)
        raise


def run_parallel_fc_postprocessing(
    fc_outputs,
    samtools_exec,
    total_threads,
    gene_map,
    gene_models,
    collect_coverage,
    intron_index,
    intron_starts,
    coverage_fractions,
    coverage_sample_seed,
):
    """Process Internal and UMI FC-BAMs concurrently without changing order.

    Each worker runs the same per-read implementation used by the serial path.
    Only independent source BAMs are parallelised; the returned list follows
    ``fc_outputs`` order so final BAM concatenation remains deterministic.
    """
    if len(fc_outputs) < 2:
        raise ValueError("parallel FC-BAM processing requires at least two inputs")
    if not _parallel_postprocess_supported():
        raise RuntimeError("parallel FC-BAM processing requires fork support")

    context = multiprocessing.get_context("fork")
    worker_count = len(fc_outputs)
    # Each process owns one Python core plus a BGZF reader and writer. Bound
    # both htslib pools so two workers do not each consume the full CLI budget.
    io_threads = max(1, (max(1, int(total_threads)) - worker_count) // (2 * worker_count))
    jobs = []
    started = time.perf_counter()
    print(
        f"Parallel FC-BAM post-processing: {worker_count} workers, "
        f"{io_threads} BAM I/O thread(s) per reader/writer.",
        flush=True,
    )

    try:
        for source_label, fc_bam, strand_mode in fc_outputs:
            processed_bam = _temporary_output_path(fc_bam, suffix=".processed.bam")
            result_json = _temporary_output_path(fc_bam, suffix=".postprocess.json")
            process = context.Process(
                target=_postprocess_fc_bam_worker,
                args=(
                    fc_bam,
                    processed_bam,
                    result_json,
                    samtools_exec,
                    io_threads,
                    gene_map,
                    source_label,
                    gene_models,
                    collect_coverage,
                    intron_index,
                    intron_starts,
                    strand_mode,
                    coverage_fractions[source_label],
                    coverage_sample_seed,
                ),
                name=f"mfsflow-fc-{source_label.lower()}",
            )
            jobs.append(
                {
                    "source": source_label,
                    "input": fc_bam,
                    "output": processed_bam,
                    "result": result_json,
                    "process": process,
                }
            )

        for job in jobs:
            job["process"].start()
        for job in jobs:
            job["process"].join()

        failures = [
            f"{job['source']} rc={job['process'].exitcode}"
            for job in jobs
            if job["process"].exitcode != 0
        ]
        if failures:
            raise RuntimeError("FC-BAM post-processing failed: " + "; ".join(failures))

        results = []
        for job in jobs:
            if not os.path.exists(job["output"]) or os.path.getsize(job["output"]) == 0:
                raise RuntimeError(
                    f"FC-BAM post-processing produced no BAM for {job['source']}: {job['output']}"
                )
            with open(job["result"], "r", encoding="utf-8") as handle:
                payload = json.load(handle)
            results.append(
                (
                    job["source"],
                    job["input"],
                    job["output"],
                    payload.get("read_stats", {}),
                    payload.get("coverage", [0] * 100),
                    int(payload.get("coverage_reads", 0)),
                )
            )
        print(
            f"Parallel FC-BAM post-processing finished "
            f"({time.perf_counter() - started:.2f}s).",
            flush=True,
        )
        return results
    except BaseException:
        for job in jobs:
            process = job["process"]
            if process.pid is not None and process.is_alive():
                process.terminate()
        for job in jobs:
            process = job["process"]
            if process.pid is not None:
                process.join()
            for key in ("output", "result"):
                path = job[key]
                if os.path.exists(path):
                    os.remove(path)
        raise
    finally:
        for job in jobs:
            result_json = job["result"]
            if os.path.exists(result_json):
                os.remove(result_json)

def split_bam_smartseq3(bam_file, threads, samtools_exec):
    print("Splitting BAM for Smart-seq3 processing (One-pass Optimized)...")
    prefix = bam_file.replace('.bam', '')
    umi_bam = f"{prefix}.UMI.bam"
    internal_bam = f"{prefix}.internal.bam"

    # Method 1: Try pysam (Fastest/Cleanest if installed)
    try:
        import pysam
        print("Using pysam for splitting...")
        read_threads = max(1, int(threads) // 2)
        write_threads = max(1, int(threads) // 4)

        with pysam.AlignmentFile(bam_file, "rb", threads=read_threads) as infile:
            with pysam.AlignmentFile(umi_bam, "wb", template=infile, threads=write_threads) as out_umi, \
                 pysam.AlignmentFile(internal_bam, "wb", template=infile, threads=write_threads) as out_int:

                for read in infile:
                    try:
                        val = read.get_tag('UR')
                    except KeyError:
                        val = None
                    if val:
                        out_umi.write(read)
                    else:
                        out_int.write(read)
        return internal_bam, umi_bam
    except ImportError:
        pass # Fallback to subprocess

    # Method 2: Subprocess Pipe
    print("pysam not found, using samtools pipe...")
    buf_size = 64 * 1024 * 1024

    cmd_in = [samtools_exec, 'view', '-h', '-@', str(max(1, int(threads)//2)), bam_file]
    proc_in = subprocess.Popen(cmd_in, stdout=subprocess.PIPE, text=True, bufsize=buf_size)

    cmd_umi = [samtools_exec, 'view', '-b', '-@', str(max(1, int(threads)//4)), '-o', umi_bam, '-']
    proc_umi = subprocess.Popen(cmd_umi, stdin=subprocess.PIPE, text=True, bufsize=buf_size)

    cmd_int = [samtools_exec, 'view', '-b', '-@', str(max(1, int(threads)//4)), '-o', internal_bam, '-']
    proc_int = subprocess.Popen(cmd_int, stdin=subprocess.PIPE, text=True, bufsize=buf_size)

    try:
        for line in proc_in.stdout:
            if line.startswith('@'):
                proc_umi.stdin.write(line)
                proc_int.stdin.write(line)
                continue

            if 'UR:Z:' in line and 'UR:Z:\t' not in line:
                proc_umi.stdin.write(line)
            else:
                proc_int.stdin.write(line)

    except BrokenPipeError:
        print("Error: Broken Pipe during BAM splitting.")
        raise
    finally:
        if proc_in.stdout: proc_in.stdout.close()
        if proc_umi.stdin: proc_umi.stdin.close()
        if proc_int.stdin: proc_int.stdin.close()
        proc_in.wait()
        proc_umi.wait()
        proc_int.wait()

    return internal_bam, umi_bam

def _load_prefiltered_unused_bc_reads(out_dir, project):
    """Load pre-Mapping dropped Unused BC pair counts, if recorded."""
    stats_path = os.path.join(stats_dir(out_dir), f"{project}.unused_bc_stats.json")
    if not os.path.isfile(stats_path):
        return 0
    try:
        with open(stats_path, "r", encoding="utf-8") as handle:
            payload = json.load(handle)
        return max(0, int(payload.get("unused_bc_reads", 0)))
    except (OSError, ValueError, TypeError):
        return 0


def _resolve_mfs_accel(config):
    """Return path to native mfs-accel executable if available, else None."""
    try:
        from mfsflow.tool_runtime import resolve_mfs_accel
        return resolve_mfs_accel(config)
    except ImportError:
        return None


def run_rust_fc_postprocessing(
    mfs_accel_exec,
    fc_outputs,
    total_threads,
    gtf_file,
    intron_saf,
    collect_coverage,
    coverage_fractions,
    coverage_sample_seed,
    parallel=True,
):
    """Run native Rust mfs-accel fc-postprocess for each FC-BAM."""
    run_concurrently = bool(parallel and len(fc_outputs) > 1 and int(total_threads) >= 2)
    worker_count = len(fc_outputs) if run_concurrently else 1
    threads_per_worker = max(1, int(total_threads) // worker_count)
    jobs = []
    started = time.perf_counter()
    print(
        f"Rust FC-BAM post-processing ({mfs_accel_exec}): "
        f"{worker_count} worker(s), {threads_per_worker} thread(s)/worker.",
        flush=True,
    )

    try:
        for source_label, fc_bam, strand_mode in fc_outputs:
            processed_bam = _temporary_output_path(fc_bam, suffix=".processed.bam")
            result_json = _temporary_output_path(fc_bam, suffix=".postprocess.json")
            cmd = [
                mfs_accel_exec,
                "fc-postprocess",
                "--input",
                fc_bam,
                "--output",
                processed_bam,
                "--stats-out",
                result_json,
                "--source-label",
                source_label,
                "--strand-mode",
                str(strand_mode),
                "--coverage-sample-fraction",
                str(coverage_fractions[source_label]),
                "--coverage-sample-seed",
                str(coverage_sample_seed),
                "--threads",
                str(threads_per_worker),
            ]
            if gtf_file and os.path.exists(gtf_file):
                cmd.extend(["--gtf", gtf_file])
            if intron_saf and os.path.exists(intron_saf):
                cmd.extend(["--intron-saf", intron_saf])
            if collect_coverage:
                cmd.append("--collect-coverage")

            proc = subprocess.Popen(cmd)
            job = {
                "source": source_label,
                "input": fc_bam,
                "output": processed_bam,
                "result": result_json,
                "process": proc,
            }
            jobs.append(job)
            if not run_concurrently:
                rc = proc.wait()
                if rc:
                    raise RuntimeError(f"Rust FC-BAM post-processing failed: {source_label} rc={rc}")

        if run_concurrently:
            for job in jobs:
                job["process"].wait()

        failures = [
            f"{job['source']} rc={job['process'].returncode}"
            for job in jobs
            if job["process"].returncode != 0
        ]
        if failures:
            raise RuntimeError("Rust FC-BAM post-processing failed: " + "; ".join(failures))

        results = []
        for job in jobs:
            if not os.path.exists(job["output"]) or os.path.getsize(job["output"]) == 0:
                raise RuntimeError(
                    f"Rust FC-BAM post-processing produced no BAM for {job['source']}: {job['output']}"
                )
            with open(job["result"], "r", encoding="utf-8") as handle:
                payload = json.load(handle)
            results.append(
                (
                    job["source"],
                    job["input"],
                    job["output"],
                    payload.get("read_stats", {}),
                    payload.get("coverage", [0] * 100),
                    int(payload.get("coverage_reads", 0)),
                )
            )
        print(
            f"Rust FC-BAM post-processing finished ({time.perf_counter() - started:.2f}s).",
            flush=True,
        )
        return results
    except BaseException:
        for job in jobs:
            proc = job["process"]
            if proc.poll() is None:
                proc.terminate()
        for job in jobs:
            proc = job["process"]
            proc.wait()
            for key in ("output", "result"):
                path = job[key]
                if os.path.exists(path):
                    os.remove(path)
        raise
    finally:
        for job in jobs:
            result_json = job["result"]
            if os.path.exists(result_json):
                os.remove(result_json)


def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('yaml_file')
    parser.add_argument('--umi_bam', required=False, help="Aligned UMI BAM")
    parser.add_argument('--internal_bam', required=False, help="Aligned Internal BAM")
    parser.add_argument("--matrix-only", action="store_true", help="Count matrices without writing a tagged BAM")
    with ExitStack() as cleanup:
        run(parser.parse_args(), cleanup)


def run(args, cleanup):

    yaml_file = args.yaml_file
    config = load_config(yaml_file)

    project = config['project']
    out_dir = config['out_dir']
    num_threads = int(config.get('num_threads', 4))
    samtools_exec = config.get('samtools_exec', 'samtools')
    featurecounts_exec = config.get('featureCounts_exec', 'featureCounts')

    if args.matrix_only and any(
        _config_bool(config.get(key)) for key in ("make_sorted_bam", "make_ub_bam")
    ):
        raise ValueError("--matrix-only requires both BAM output options to be disabled.")

    check_dependencies(samtools_exec, featurecounts_exec)

    gtf_file = os.path.join(out_dir, f"{project}.final_annot.gtf")
    final_bam = os.path.join(out_dir, f"{project}.filtered.Aligned.GeneTagged.bam")

    counting_opts = config.get('counting_opts', {})

    print(f"Processing Project: {project} with {num_threads} threads.")

    umi_bam = args.umi_bam
    internal_bam = args.internal_bam

    if not umi_bam or not internal_bam:
        umi_bam = os.path.join(out_dir, f"{project}.filtered.tagged.umi.Aligned.out.bam")
        internal_bam = os.path.join(out_dir, f"{project}.filtered.tagged.internal.Aligned.out.bam")

    # Check existence
    if not os.path.exists(umi_bam) and not os.path.exists(internal_bam):
        print("Error: Input BAMs not found.")
        print(f"Checked UMI BAM: {umi_bam}")
        print(f"Checked Internal BAM: {internal_bam}")
        sys.exit(1)

    header_bam = umi_bam if os.path.exists(umi_bam) else internal_bam
    valid_chroms = get_bam_chromosomes(header_bam, samtools_exec)

    saf_dir = expression_dir(out_dir)
    if not os.path.exists(saf_dir): os.makedirs(saf_dir)

    saf_prefix = os.path.join(saf_dir, f"{project}")

    reference_opts = config.get("reference", {})
    exon_extension_flag = _config_bool(reference_opts.get("exon_extension"), default=False)
    extension_length = int(reference_opts.get("extension_length", 0))
    buffer_length = int(reference_opts.get("buffer_length", extension_length // 2))

    combined_saf, gene_map = parse_gtf_and_create_saf(
        gtf_file, saf_prefix, valid_chroms,
        exon_extension=exon_extension_flag,
        extension_length=extension_length,
        buffer_length=buffer_length
    )
    saf_paths = saf_paths_from_prefix(saf_prefix)

    collect_coverage = _config_bool(config.get("make_stats"), default=True)
    performance_opts = config.get("performance_opts", {}) or {}
    use_rust_postprocess = _config_bool(
        performance_opts.get("use_rust_fc_postprocess"),
        default=True,
    )
    mfs_accel_exec = _resolve_mfs_accel(config) if use_rust_postprocess and not args.matrix_only else None
    gene_models = load_gene_models(gtf_file) if (collect_coverage and not mfs_accel_exec) else {}

    fc_outputs = []
    total_read_stats = collections.defaultdict(lambda: collections.defaultdict(int))
    total_cov_umi = [0] * 100
    total_cov_int = [0] * 100
    total_cov_umi_reads = 0
    total_cov_int_reads = 0
    total_cov_umi_fraction = 1.0
    total_cov_int_fraction = 1.0

    def merge_stats(dest_stats, src_stats):
        for bc, counts in src_stats.items():
            for cat, val in counts.items():
                dest_stats[bc][cat] += val

    def merge_coverage(dest_cov, src_cov):
        for i in range(100):
            dest_cov[i] += src_cov[i]

    count_introns = _config_bool(counting_opts.get("introns"), default=True)
    featurecounts_strategy = str(counting_opts.get("featurecounts_strategy", "hybrid")).strip().lower()
    read_layout = str(config.get('read_layout', 'PE') or 'PE').upper()
    use_r_order = featurecounts_strategy in {"r", "r_order", "two_pass", "exact"}
    fraction_overlap = counting_opts.get("fraction_overlap", 0)
    allow_multi_overlap = _config_bool(counting_opts.get("multi_overlap"), default=False)
    gene_body_max_reads = int(counting_opts.get("gene_body_max_reads", 12000000) or 0)
    gene_body_sample_seed = int(counting_opts.get("gene_body_sample_seed", 42) or 42)
    umi_strand_mode, internal_strand_mode = resolve_counting_strand_modes(counting_opts)
    print(
        f"featureCounts opts: strategy={featurecounts_strategy}, "
        f"multi_overlap={allow_multi_overlap}, fraction_overlap={fraction_overlap}, "
        f"read_layout={read_layout}, umi_strand={umi_strand_mode}, internal_strand={internal_strand_mode}, "
        f"gene_body_max_reads={gene_body_max_reads}, gene_body_sample_seed={gene_body_sample_seed}"
    )
    intron_index, intron_starts = ({}, {})
    if count_introns and not use_r_order:
        if mfs_accel_exec:
            print(
                f"Using hybrid counting: exon featureCounts + Rust intron assignment "
                f"({saf_paths['intron']})."
            )
        else:
            intron_index, intron_starts = load_saf_interval_index(saf_paths["intron"])
            print(
                f"Using hybrid counting: exon featureCounts + Python intron assignment "
                f"({sum(len(v) for v in intron_index.values())} intron intervals)."
            )
    elif use_r_order:
        print("Using R-order counting: exon featureCounts followed by intron featureCounts.")

    # Process Internal
    if os.path.exists(internal_bam):
        print("Running featureCounts for Internal Reads...")
        fc_prefix_int = internal_bam + ".fc"
        if use_r_order:
            fc_out_int = run_featurecounts_r_order(
                featurecounts_exec,
                internal_bam,
                saf_paths["exon"],
                saf_paths["intron"],
                fc_prefix_int,
                num_threads,
                internal_strand_mode,
                "Internal",
                read_layout=read_layout,
                count_introns=count_introns,
                fraction_overlap=fraction_overlap,
                allow_multi_overlap=allow_multi_overlap,
            )
        else:
            fc_out_int = run_featurecounts_cmd(
                featurecounts_exec,
                internal_bam,
                saf_paths["exon"],
                f"{fc_prefix_int}.exon",
                num_threads,
                internal_strand_mode,
                "Internal_Exon",
                read_layout=read_layout,
                fraction_overlap=fraction_overlap,
                allow_multi_overlap=allow_multi_overlap,
            )
        fc_outputs.append(("Internal", fc_out_int, internal_strand_mode))

    # Process UMI
    if os.path.exists(umi_bam):
        print("Running featureCounts for UMI Reads...")
        fc_prefix_umi = umi_bam + ".fc"
        if use_r_order:
            fc_out_umi = run_featurecounts_r_order(
                featurecounts_exec,
                umi_bam,
                saf_paths["exon"],
                saf_paths["intron"],
                fc_prefix_umi,
                num_threads,
                umi_strand_mode,
                "UMI",
                read_layout=read_layout,
                count_introns=count_introns,
                fraction_overlap=fraction_overlap,
                allow_multi_overlap=allow_multi_overlap,
            )
        else:
            fc_out_umi = run_featurecounts_cmd(
                featurecounts_exec,
                umi_bam,
                saf_paths["exon"],
                f"{fc_prefix_umi}.exon",
                num_threads,
                umi_strand_mode,
                "UMI_Exon",
                read_layout=read_layout,
                fraction_overlap=fraction_overlap,
                allow_multi_overlap=allow_multi_overlap,
            )
        fc_outputs.append(("UMI", fc_out_umi, umi_strand_mode))

    if not fc_outputs:
        print("Error: No BAMs processed.")
        sys.exit(1)

    try:
        import pysam
    except ImportError:
        pysam = None

    coverage_fractions = {}
    for source_label, fc_bam, _fc_strand_mode in fc_outputs:
        # Summary-based estimate may include supplementary alignments because
        # featureCounts --primary only filters FLAG 0x100. This affects sample
        # depth, not the deterministic per-read classification below.
        mapped_for_cov = (
            primary_mapped_for_coverage(fc_bam, samtools_exec, read_layout)
            if collect_coverage else 0
        )
        cov_fraction = coverage_sampling_fraction(mapped_for_cov, gene_body_max_reads)
        coverage_fractions[source_label] = cov_fraction
        print(
            f"Gene body coverage sampling ({source_label}): "
            f"mapped={mapped_for_cov}, fraction={cov_fraction:.6f}"
        )

    performance_opts = config.get("performance_opts", {}) or {}
    parallel_postprocess = _config_bool(
        performance_opts.get("parallel_counting_postprocess"),
        default=True,
    )
    use_parallel_postprocess = bool(
        parallel_postprocess
        and pysam is not None
        and len(fc_outputs) > 1
        and num_threads >= 4
        and _parallel_postprocess_supported()
    )

    pass1_store = None
    if args.matrix_only:
        if pysam is None:
            raise RuntimeError("Matrix-only counting requires pysam.")
        from mfsflow.scripts import dge_analysis as dge

        _, barcode_set = dge.load_barcodes(out_dir, project)
        gene_ids, _ = dge.load_genes_from_gtf(gtf_file)
        pass1_store, store_path = dge.open_pass1_store(out_dir, project, performance_opts.get("tmp_root"))
        cleanup.callback(dge.close_pass1_store, pass1_store, store_path)
        counts = dge.Pass1Counts(barcode_set, set(gene_ids), count_introns, collect_coverage)

        class MatrixSink:
            pending = 0

            def write(self, record):
                counts.add(record)
                self.pending += 1
                if self.pending == 65536:
                    self.flush()

            def flush(self):
                if self.pending:
                    dge.store_pass1_result(pass1_store, *counts.result(), commit=False)
                    counts.clear()
                    self.pending = 0

        sink = MatrixSink()
    staged_final_bam = None if args.matrix_only else _temporary_output_path(final_bam, suffix=".tmp.bam")
    try:
        if args.matrix_only:
            print("Counting DGE directly from featureCounts assignments without a tagged BAM.", flush=True)
            for source_label, fc_bam, strand_mode in fc_outputs:
                fraction = coverage_fractions[source_label]
                stats, coverage, reads = process_bam_and_calculate_stats(
                    fc_bam, None, samtools_exec, num_threads, gene_map,
                    source_label=source_label, gene_models=gene_models,
                    collect_coverage=collect_coverage, output_handle=sink,
                    intron_index=intron_index, intron_starts=intron_starts,
                    strand_mode=strand_mode, coverage_sample_fraction=fraction,
                    coverage_sample_seed=gene_body_sample_seed,
                )
                merge_stats(total_read_stats, stats)
                if source_label == "UMI":
                    merge_coverage(total_cov_umi, coverage)
                    total_cov_umi_reads += reads
                    total_cov_umi_fraction = fraction
                else:
                    merge_coverage(total_cov_int, coverage)
                    total_cov_int_reads += reads
                    total_cov_int_fraction = fraction
            sink.flush()
            pass1_store.commit()
            dge.finalize_pass1_store(pass1_store)
        elif mfs_accel_exec:
            intron_saf_arg = saf_paths["intron"] if (count_introns and not use_r_order) else None
            rust_results = run_rust_fc_postprocessing(
                mfs_accel_exec,
                fc_outputs,
                num_threads,
                gtf_file,
                intron_saf_arg,
                collect_coverage,
                coverage_fractions,
                gene_body_sample_seed,
                parallel=parallel_postprocess,
            )
            processed_bams = [result[2] for result in rust_results]
            try:
                if len(processed_bams) == 1:
                    os.replace(processed_bams[0], staged_final_bam)
                else:
                    print(
                        f"Concatenating {len(processed_bams)} Rust-processed FC-BAMs in source order...",
                        flush=True,
                    )
                    subprocess.check_call(
                        [samtools_exec, "cat", "-o", staged_final_bam] + processed_bams
                    )

                for source_label, _fc_bam, _processed_bam, r_stats, cov, cov_reads in rust_results:
                    merge_stats(total_read_stats, r_stats)
                    if source_label == "UMI":
                        merge_coverage(total_cov_umi, cov)
                        total_cov_umi_reads += cov_reads
                        total_cov_umi_fraction = coverage_fractions[source_label]
                    else:
                        merge_coverage(total_cov_int, cov)
                        total_cov_int_reads += cov_reads
                        total_cov_int_fraction = coverage_fractions[source_label]
            finally:
                for processed_bam in processed_bams:
                    if os.path.exists(processed_bam):
                        os.remove(processed_bam)
        elif use_parallel_postprocess:
            parallel_results = run_parallel_fc_postprocessing(
                fc_outputs,
                samtools_exec,
                num_threads,
                gene_map,
                gene_models,
                collect_coverage,
                intron_index,
                intron_starts,
                coverage_fractions,
                gene_body_sample_seed,
            )
            processed_bams = [result[2] for result in parallel_results]
            try:
                print(
                    f"Concatenating {len(processed_bams)} processed FC-BAMs "
                    f"in source order...",
                    flush=True,
                )
                subprocess.check_call(
                    [
                        samtools_exec,
                        "cat",
                        "-o",
                        staged_final_bam,
                    ] + processed_bams
                )

                for source_label, _fc_bam, _processed_bam, r_stats, cov, cov_reads in parallel_results:
                    merge_stats(total_read_stats, r_stats)
                    if source_label == "UMI":
                        merge_coverage(total_cov_umi, cov)
                        total_cov_umi_reads += cov_reads
                        total_cov_umi_fraction = coverage_fractions[source_label]
                    else:
                        merge_coverage(total_cov_int, cov)
                        total_cov_int_reads += cov_reads
                        total_cov_int_fraction = coverage_fractions[source_label]
            finally:
                for processed_bam in processed_bams:
                    if os.path.exists(processed_bam):
                        os.remove(processed_bam)
        elif pysam is not None:
            if parallel_postprocess and len(fc_outputs) > 1:
                print(
                    "Parallel FC-BAM post-processing unavailable; using the "
                    "serial order-preserving path.",
                    flush=True,
                )
            print(f"Writing final GeneTagged BAM directly: {staged_final_bam}")
            with pysam.AlignmentFile(fc_outputs[0][1], "rb", threads=int(num_threads)) as template_in:
                with pysam.AlignmentFile(staged_final_bam, "wb", template=template_in, threads=int(num_threads)) as final_out:
                    for source_label, fc_bam, fc_strand_mode in fc_outputs:
                        cov_fraction = coverage_fractions[source_label]
                        r_stats, cov, cov_reads = process_bam_and_calculate_stats(
                            fc_bam, staged_final_bam, samtools_exec, num_threads,
                            gene_map, source_label=source_label, gene_models=gene_models,
                            collect_coverage=collect_coverage, output_handle=final_out,
                            intron_index=intron_index, intron_starts=intron_starts,
                            strand_mode=fc_strand_mode,
                            coverage_sample_fraction=cov_fraction,
                            coverage_sample_seed=gene_body_sample_seed,
                        )
                        merge_stats(total_read_stats, r_stats)
                        if source_label == "UMI":
                            merge_coverage(total_cov_umi, cov)
                            total_cov_umi_reads += cov_reads
                            total_cov_umi_fraction = cov_fraction
                        else:
                            merge_coverage(total_cov_int, cov)
                            total_cov_int_reads += cov_reads
                            total_cov_int_fraction = cov_fraction
        else:
            print("pysam unavailable for direct final BAM writing; falling back to intermediate BAM merge.")
            bams_to_merge = []
            for source_label, fc_bam, fc_strand_mode in fc_outputs:
                processed_bam = fc_bam + ".processed.bam"
                cov_fraction = coverage_fractions[source_label]
                r_stats, cov, cov_reads = process_bam_and_calculate_stats(
                    fc_bam, processed_bam, samtools_exec, num_threads,
                    gene_map, source_label=source_label, gene_models=gene_models,
                    collect_coverage=collect_coverage,
                    intron_index=intron_index, intron_starts=intron_starts,
                    strand_mode=fc_strand_mode,
                    coverage_sample_fraction=cov_fraction,
                    coverage_sample_seed=gene_body_sample_seed,
                )
                merge_stats(total_read_stats, r_stats)
                if source_label == "UMI":
                    merge_coverage(total_cov_umi, cov)
                    total_cov_umi_reads += cov_reads
                    total_cov_umi_fraction = cov_fraction
                else:
                    merge_coverage(total_cov_int, cov)
                    total_cov_int_reads += cov_reads
                    total_cov_int_fraction = cov_fraction
                bams_to_merge.append(processed_bam)

            if len(bams_to_merge) == 1:
                os.replace(bams_to_merge[0], staged_final_bam)
            else:
                print("Merging BAMs with samtools cat...")
                cmd = [samtools_exec, 'cat', '-o', staged_final_bam] + bams_to_merge
                subprocess.check_call(cmd)
                for b in bams_to_merge:
                    if os.path.exists(b):
                        os.remove(b)

        if staged_final_bam:
            os.replace(staged_final_bam, final_bam)
    finally:
        if staged_final_bam and os.path.exists(staged_final_bam):
            os.remove(staged_final_bam)

    cleanup_featurecounts_intermediates([umi_bam, internal_bam])

    # Save Stats
    prefiltered_unused = _load_prefiltered_unused_bc_reads(out_dir, project)
    if prefiltered_unused > 0:
        total_read_stats["__NO_CB__"]["Unused BC"] += prefiltered_unused

    stats_out = os.path.join(stats_dir(out_dir), f"{project}.read_stats.json")
    if not os.path.exists(os.path.dirname(stats_out)):
        os.makedirs(os.path.dirname(stats_out))

    stats_data = {
        "read_count_unit": "read_pairs" if read_layout == "PE" else "reads",
        "read_stats": total_read_stats,
        "coverage_umi": total_cov_umi,
        "coverage_int": total_cov_int,
        "coverage_umi_reads": total_cov_umi_reads,
        "coverage_internal_reads": total_cov_int_reads,
        "coverage_umi_sample_fraction": total_cov_umi_fraction,
        "coverage_internal_sample_fraction": total_cov_int_fraction,
        "coverage_sample_seed": gene_body_sample_seed,
        "coverage_target_reads": gene_body_max_reads
    }
    temporary_stats = _temporary_output_path(stats_out, suffix=".tmp.json")
    try:
        with open(temporary_stats, 'w', encoding='utf-8') as f:
            json.dump(stats_data, f)
            f.flush()
            os.fsync(f.fileno())
        os.replace(temporary_stats, stats_out)
    finally:
        if os.path.exists(temporary_stats):
            os.remove(temporary_stats)

    if pass1_store is not None:
        dge.process_bam_and_matrix(
            None, None, config, num_threads, samtools_exec, pass1_store=pass1_store,
        )
    print("FeatureCounts pipeline finished successfully.")

if __name__ == "__main__":
    main()
