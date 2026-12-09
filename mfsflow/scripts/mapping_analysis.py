#!/usr/bin/env python3
"""
Mapping analysis for standalone script execution.

This module performs read mapping analysis, including alignment statistics,
mapping quality assessment, and read distribution analysis for single-cell
RNA sequencing data processing.
"""

import sys
import os
import subprocess
import shutil
import collections
import itertools
import gzip
import shlex
import time

try:
    from mfsflow.path_layout import barcode_dir, load_config, stats_dir
except ImportError:
    from path_layout import barcode_dir, load_config, stats_dir

def config_bool(value):
    if isinstance(value, str):
        return value.strip().lower() in {"1", "true", "yes", "y", "on"}
    return bool(value)


def run_cmd(cmd, shell=True):
    print(f"Running: {cmd}")
    subprocess.check_call(cmd, shell=shell)

def get_bam_read_length(bam_file, samtools, n_reads=1000):
    proc = subprocess.Popen(
        [samtools, 'view', bam_file],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        bufsize=1,
    )
    lengths = collections.Counter()
    try:
        for line in itertools.islice(proc.stdout, n_reads):
            parts = line.rstrip('\n').split('\t')
            if len(parts) > 9:
                lengths[len(parts[9])] += 1
    finally:
        try:
            proc.stdout.close()
        except Exception:
            pass
        proc.terminate()
        proc.wait()

    # rc=0: success
    # rc=-15: SIGTERM (we terminated it)
    # rc=-13: SIGPIPE (we closed the pipe while it was writing, expected)
    if proc.returncode not in (0, -15, -13):
        stderr = proc.stderr.read().strip() if proc.stderr else ''
        raise RuntimeError(f"samtools view failed (rc={proc.returncode}) for {bam_file}: {stderr}")

    if not lengths:
        return 0

    return lengths.most_common(1)[0][0]


def get_stream_corrected_read_length(
    bam_files,
    bc_bin_file,
    expect_id_file,
    target_type,
    n_reads=1000,
    drop_unassigned=False,
):
    """
    Estimate read length after the same streaming barcode correction used before STAR.
    This preserves STAR sjdbOverhang behavior when raw tagged chunks are streamed
    directly instead of pre-writing corrected UMI/internal BAM chunks.
    """
    try:
        import pysam
        try:
            from mfsflow.scripts.barcode_corrector import correct_read_barcode, load_bc_map, load_id_map
        except ImportError:
            from barcode_corrector import correct_read_barcode, load_bc_map, load_id_map
    except ImportError:
        return 0

    bc_map = load_bc_map(bc_bin_file)
    id_map, internal_bcs = load_id_map(expect_id_file, strict=True)
    lengths = collections.Counter()
    seen = 0

    for bam_file in bam_files:
        try:
            bam = pysam.AlignmentFile(bam_file, "rb", check_sq=False)
        except Exception:
            continue
        with bam:
            for read in bam:
                correction = correct_read_barcode(
                    read,
                    bc_map,
                    id_map,
                    internal_bcs,
                    skip_unassigned_adjustment=drop_unassigned,
                )
                if drop_unassigned and (correction is None or not correction.well_id):
                    continue
                if correction is None:
                    if target_type != "umi":
                        continue
                else:
                    if target_type == "umi" and correction.is_internal:
                        continue
                    if target_type == "internal" and not correction.is_internal:
                        continue

                query_sequence = read.query_sequence
                if query_sequence:
                    lengths[len(query_sequence)] += 1
                    seen += 1
                    if seen >= n_reads:
                        return lengths.most_common(1)[0][0]

    if not lengths:
        return 0
    return lengths.most_common(1)[0][0]


def determine_target_read_length(
    bam_files,
    target_type,
    streams_raw_chunks,
    bc_bin_file,
    expect_id_file,
    samtools,
    drop_unassigned=False,
):
    read_len = 0
    if streams_raw_chunks and bam_files:
        read_len = get_stream_corrected_read_length(
            bam_files,
            bc_bin_file,
            expect_id_file,
            target_type,
            drop_unassigned=drop_unassigned,
        )
    if read_len <= 0 and bam_files:
        read_len = get_bam_read_length(bam_files[0], samtools)
    return read_len


def get_dir_size_gb(path):
    try:
        out = subprocess.check_output(['du', '-sk', path], text=True).split('\t', 1)[0]
        kb = float(out.strip())
        return kb / (1024 * 1024)
    except Exception:
        return 25.0


def read_star_index_params(star_index):
    params = {}
    param_file = os.path.join(star_index, "genomeParameters.txt")
    if not os.path.exists(param_file):
        return params

    with open(param_file, "r") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if "\t" in line:
                key, value = line.split("\t", 1)
            else:
                parts = line.split(None, 1)
                if len(parts) != 2:
                    continue
                key, value = parts
            params[key.strip()] = value.strip()
    return params


def read_star_index_chromosomes(star_index):
    chr_file = os.path.join(star_index, "chrName.txt")
    if not os.path.exists(chr_file):
        return set()
    with open(chr_file, "r") as handle:
        return {line.strip() for line in handle if line.strip()}


def star_index_has_embedded_sjdb(index_params):
    for key in ("sjdbGTFfile", "sjdbFileChrStartEnd", "sjdbInsertSave"):
        value = index_params.get(key, "")
        if value and value not in ("-", "None", "0"):
            return True
    overhang = index_params.get("sjdbOverhang", "")
    return bool(overhang and overhang not in ("-", "None", "0"))


def build_star_misc_base(
    star_index,
    num_threads,
    read_layout,
    index_has_sjdb,
    final_gtf,
    read_len,
    samtools,
    samtools_threads=1,
):
    samtools_threads = max(0, int(samtools_threads))
    misc_parts = [
        "--genomeDir", star_index,
        "--runThreadN", str(num_threads),
        "--readFilesType", "SAM", read_layout,
        # stream_corrector.py outputs BAM (binary); samtools view decodes it for STAR.
        "--readFilesCommand", shlex.join([samtools, "view", "-@", str(samtools_threads)]),
        "--outSAMmultNmax", "1",
        "--outFilterMultimapNmax", "50",
        "--outSAMunmapped", "Within",
        "--outSAMtype", "BAM", "Unsorted",
        "--limitOutSJcollapsed", "5000000",
    ]
    if not index_has_sjdb:
        if read_len <= 0:
            raise ValueError("Unable to determine read length required for STAR sjdbOverhang.")
        misc_parts[2:2] = [
            "--sjdbGTFfile", final_gtf,
            "--sjdbOverhang", str(read_len - 1),
        ]
    return misc_parts


def build_star_command(star_exec, misc_args, extra_params, two_pass, output_prefix):
    """Build a STAR argv list without shell interpolation."""
    if isinstance(extra_params, str):
        extra_args = shlex.split(extra_params)
    else:
        extra_args = list(extra_params or [])
    command = [star_exec] + list(misc_args) + extra_args
    if two_pass:
        command.extend(["--twopassMode", "Basic"])
    command.extend(["--readFilesIn", "/dev/stdin", "--outFileNamePrefix", output_prefix])
    return command

def setup_gtf(config, project, out_dir, samtools):
    # Handle additional files
    gtf = config['reference']['GTF_file']
    additional_files = config['reference'].get('additional_files', [])
    if isinstance(additional_files, str):
        additional_files = [additional_files] if additional_files.strip() else []
    star_index = config['reference'].get('STAR_index', '')
    if not additional_files:
        final_gtf = os.path.join(out_dir, f"{project}.final_annot.gtf")
        if str(gtf).lower().endswith(".gz"):
            with gzip.open(gtf, "rt") as infile, open(final_gtf, "w") as outfile:
                shutil.copyfileobj(infile, outfile)
        else:
            shutil.copyfile(gtf, final_gtf)
        return final_gtf, ""
    
    # Process additional fasta
    add_gtf_path = os.path.join(out_dir, "additional_sequence_annot.gtf")
    additional_chroms = set()
    with open(add_gtf_path, 'w') as out_f:
        for fa in additional_files:
            # Get lengths using samtools faidx
            # Assuming faidx exists? If not generate it.
            if not os.path.exists(fa + ".fai"):
                subprocess.run([samtools, "faidx", fa], check=True)
            
            with open(fa + ".fai") as fai:
                for line in fai:
                    parts = line.split('\t')
                    name = parts[0]
                    length = parts[1]
                    additional_chroms.add(name)
                    # Write custom GTF line
                    # R code: gene_id "name"; transcript_id "name"; ...
                    attr = f'gene_id "{name}"; transcript_id "{name}"; exon_number "1"; gene_name "{name}"; gene_biotype "User"; transcript_name "{name}"; exon_id "{name}"'
                    out_f.write(f"{name}\tUser\texon\t1\t{length}\t.\t+\t.\t{attr}\n")

    index_chroms = read_star_index_chromosomes(star_index)
    missing_from_index = sorted(additional_chroms - index_chroms)
    if missing_from_index:
        raise ValueError(
            "additional_files contigs must already be included in the STAR index. "
            "Rebuild STAR_index before mapping. Missing contigs: "
            + ", ".join(missing_from_index)
        )

    final_gtf = os.path.join(out_dir, f"{project}.final_annot.gtf")
    with open(final_gtf, 'w') as outfile:
        # Cat original GTF
        opener = gzip.open if str(gtf).lower().endswith(".gz") else open
        with opener(gtf, 'rt') as infile:
            shutil.copyfileobj(infile, outfile)
        # Cat additional
        with open(add_gtf_path, 'r') as infile:
            shutil.copyfileobj(infile, outfile)
            
    return final_gtf, ""

def run_star_pipe(producer_args, star_args, timeout=None, producer_name="stream_corrector"):
    """
    Runs a pipeline: input producer -> STAR.

    The producer is either the Python streaming barcode corrector (raw tagged
    BAMs) or ``samtools cat`` (already corrected BAMs).

    ``timeout`` (seconds) bounds the total wait; None waits indefinitely,
    matching the historical behaviour. Configure it via
    ``performance_opts.mapping_timeout_sec`` to guard against a hung STAR.
    """
    print(f"Starting Pipeline: {shlex.join(producer_args[:3])}... -> STAR")
    print(f"STAR command: {shlex.join(star_args)}", flush=True)
    try:
        allowed_cpus = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        allowed_cpus = None
    if allowed_cpus is not None:
        print(
            f"STAR thread request/CPU affinity: "
            f"{_star_thread_request(star_args)}/{allowed_cpus}",
            flush=True,
        )

    # Start the argv-based producer without shell interpolation.
    p1 = subprocess.Popen(producer_args, stdout=subprocess.PIPE)

    # Start Consumer (STAR). argv form keeps paths and user arguments isolated.
    try:
        p2 = subprocess.Popen(star_args, stdin=p1.stdout)
    except Exception:
        p1.stdout.close()
        p1.terminate()
        p1.wait()
        raise

    # Close p1's stdout in this parent process so only p2 holds it
    p1.stdout.close()

    # Wait for both processes against one deadline. Waiting for STAR with a
    # timeout and then waiting for the producer indefinitely would still hang
    # when stream_corrector got stuck after STAR exited.
    deadline = time.monotonic() + timeout if timeout is not None else None

    def remaining_timeout():
        if deadline is None:
            return None
        return max(0.0, deadline - time.monotonic())

    try:
        p2.wait(timeout=remaining_timeout())
        p1.wait(timeout=remaining_timeout())
    except subprocess.TimeoutExpired:
        for proc in (p2, p1):
            if proc.poll() is None:
                proc.kill()
        for proc in (p2, p1):
            proc.wait()
        raise RuntimeError(
            f"Mapping stream timed out after {timeout}s (STAR/{producer_name} killed). "
            "Consider raising performance_opts.mapping_timeout_sec."
        )
    
    failures = []
    if p2.returncode != 0:
        failures.append(f"STAR exited with code {p2.returncode}")
    if p1.returncode != 0:
        failures.append(f"{producer_name} exited with code {p1.returncode}")
    if failures:
        raise RuntimeError("Mapping stream failed: " + "; ".join(failures))


def _star_thread_request(star_args):
    """Return STAR's requested worker count for diagnostics."""
    try:
        index = star_args.index("--runThreadN")
        return int(star_args[index + 1])
    except (ValueError, IndexError, TypeError):
        return "unknown"


def build_mapping_producer(
    bam_files,
    streams_raw_chunks,
    target_type,
    python_exec,
    corrector_script,
    bc_bin_file,
    expect_id_file,
    samtools,
    drop_unassigned=False,
    unused_stats_out=None,
):
    """Build the raw-correction or pre-corrected BAM input producer."""
    bam_files = list(bam_files)
    if streams_raw_chunks:
        cmd = [
            python_exec,
            corrector_script,
            "--binning", bc_bin_file,
            "--idmap", expect_id_file,
            "--type", target_type,
        ]
        if drop_unassigned:
            cmd.append("--drop-unassigned")
            if unused_stats_out:
                cmd.extend(["--unused-stats-out", unused_stats_out])
        cmd.extend(bam_files)
        return cmd, "stream_corrector"

    # Filtering already split reads into UMI/internal BAMs and assigned CC/CB.
    # Concatenating their BGZF blocks is much cheaper than decoding and
    # serializing every record through Python a second time.
    return [samtools, "cat", "-o", "-"] + bam_files, "samtools cat"

def mapping_thread_budget(num_threads, configured_view_threads=None):
    total = max(1, int(num_threads))
    if configured_view_threads is None:
        return total, max(1, min(4, total // 4))
    try:
        requested = int(str(configured_view_threads))
    except ValueError as exc:
        raise ValueError("performance_opts.samtools_view_threads must be a nonnegative integer") from exc
    if requested < 0:
        raise ValueError("performance_opts.samtools_view_threads must be a nonnegative integer")
    # samtools -@ counts only background BGZF workers.
    view_workers = min(requested, max(0, total - 2))
    return max(1, total - view_workers - 1), view_workers


def mapping_star_parameters(extra_params, additional_fasta, shared_load, index_has_sjdb, two_pass):
    params = [*shlex.split(extra_params), *shlex.split(additional_fasta)]
    if shared_load in (None, "", "NoSharedMemory"):
        return params
    if shared_load != "LoadAndKeep":
        raise ValueError("performance_opts.star_genome_load must be NoSharedMemory or LoadAndKeep")
    option_names = {arg.partition("=")[0] for arg in params if arg.startswith("--")}
    if "--genomeLoad" in option_names:
        raise ValueError("Set STAR genome loading in one place: performance_opts.star_genome_load or additional_STAR_params")
    if (
        not index_has_sjdb or two_pass or additional_fasta
        or {"--sjdbGTFfile", "--sjdbFileChrStartEnd", "--twopassMode", "--genomeFastaFiles"}.intersection(option_names)
    ):
        raise ValueError("STAR LoadAndKeep requires an index with embedded junctions, single-pass mapping, and no added reference sequences or junctions")
    return [*params, "--genomeLoad", "LoadAndKeep"]


def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('yaml_file')
    parser.add_argument('--umi_bam', required=False, help="Merged UMI Unmapped BAM")
    parser.add_argument('--internal_bam', required=False, help="Merged Internal Unmapped BAM")
    parser.add_argument('--expect_id_file', required=False, help="Path to expect_id_barcode.tsv")
    args = parser.parse_args()
        
    yaml_file = args.yaml_file
    config = load_config(yaml_file)
    
    project = config['project']
    out_dir = config['out_dir']
    num_threads = int(config.get('num_threads', 1))
    
    samtools = config.get('samtools_exec', 'samtools')
    star_exec = config.get('STAR_exec', 'STAR')
    star_index = config['reference']['STAR_index']
    
    # Executables Check
    if not shutil.which(star_exec) and not os.path.exists(star_exec):
         print(f"Error: STAR executable not found: {star_exec}")
         sys.exit(1)

    # 1. Parse Inputs
    # Support both command line args (comma separated list) and legacy/yaml lookup
    umi_bams = []
    if args.umi_bam:
        umi_bams = [x.strip() for x in args.umi_bam.split(',') if x.strip()]
    
    internal_bams = []
    if args.internal_bam:
        internal_bams = [x.strip() for x in args.internal_bam.split(',') if x.strip()]
        
    # Explicit expect_id_file argument overrides everything
    if args.expect_id_file:
        expect_id_file = args.expect_id_file
    else:
        # Fallback (legacy logic)
        barcode_config_path = config['barcodes'].get('barcode_file')
        if barcode_config_path:
            config_dir = os.path.dirname(barcode_config_path)
            expect_id_file = os.path.join(config_dir, "expect_id_barcode.tsv")
        else:
            expect_id_file = os.path.join(out_dir, "config", "expect_id_barcode.tsv")

    if not os.path.exists(expect_id_file):
        raise FileNotFoundError(f"ID Map file not found: {expect_id_file}")
    
    # Check existence
    for f in umi_bams:
        if not os.path.exists(f):
            raise FileNotFoundError(f"Input UMI BAM not found: {f}")
    for f in internal_bams:
        if not os.path.exists(f):
            raise FileNotFoundError(f"Input Internal BAM not found: {f}")

    if not umi_bams and not internal_bams:
        raise FileNotFoundError("No input unmapped BAMs found.")

    # 2. Setup GTF
    final_gtf, param_add_fa = setup_gtf(config, project, out_dir, samtools)
    star_index_params = read_star_index_params(star_index)
    index_has_sjdb = star_index_has_embedded_sjdb(star_index_params)
    performance_opts = config.get("performance_opts") or {}
    extra_params = config["reference"].get("additional_STAR_params") or ""
    two_pass = config_bool(config["counting_opts"].get("twoPass", False))
    try:
        star_params = mapping_star_parameters(
            extra_params, param_add_fa, performance_opts.get("star_genome_load"), index_has_sjdb, two_pass,
        )
        star_threads, samtools_view_threads = mapping_thread_budget(
            num_threads, performance_opts.get("samtools_view_threads"),
        )
    except ValueError as exc:
        parser.error(str(exc))

    # Define paths for corrector
    corrector_script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "stream_corrector.py")
    bc_bin_file = os.path.join(barcode_dir(out_dir), f"{project}.BCbinning.txt")
    if not os.path.exists(bc_bin_file):
        bc_bin_file = os.devnull

    umi_streams_raw_chunks = any(
        os.path.basename(path).endswith(".raw.tagged.bam") for path in umi_bams
    )
    internal_streams_raw_chunks = any(
        os.path.basename(path).endswith(".raw.tagged.bam") for path in internal_bams
    )
    raw_drop_unassigned = (config.get('performance_opts', {}) or {}).get('drop_unassigned_bc', False)
    drop_unassigned_bc = config_bool(raw_drop_unassigned)
    unused_stats_out = os.path.join(stats_dir(out_dir), f"{project}.unused_bc_stats.json")

    length_started = time.perf_counter()
    umi_read_len = determine_target_read_length(
        umi_bams,
        "umi",
        umi_streams_raw_chunks,
        bc_bin_file,
        expect_id_file,
        samtools,
        drop_unassigned=drop_unassigned_bc,
    ) if umi_bams else 0
    internal_read_len = determine_target_read_length(
        internal_bams,
        "internal",
        internal_streams_raw_chunks,
        bc_bin_file,
        expect_id_file,
        samtools,
        drop_unassigned=drop_unassigned_bc,
    ) if internal_bams else 0
    print(
        f"Mapping timing: read-length detection ({time.perf_counter() - length_started:.2f}s)",
        flush=True,
    )

    if umi_read_len > 0:
        print(f"Detected UMI Read Length: {umi_read_len}")
    if internal_read_len > 0:
        print(f"Detected Internal Read Length: {internal_read_len}")
    if index_has_sjdb:
        print("Detected STAR index already contains sjdb/GTF annotation; skipping on-the-fly --sjdbGTFfile injection.")
    else:
        print("Detected STAR index without embedded sjdb annotation; enabling on-the-fly --sjdbGTFfile injection.")

    # 4. Resource Allocation
    print(f"Mapping thread budget: STAR - {star_threads}, samtools view extra BGZF workers - {samtools_view_threads}.")

    raw_mapping_timeout = performance_opts.get('mapping_timeout_sec')
    if raw_mapping_timeout in (None, "", 0, "0"):
        mapping_timeout = None
    else:
        try:
            mapping_timeout = float(raw_mapping_timeout)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                "performance_opts.mapping_timeout_sec must be a positive number"
            ) from exc
        if mapping_timeout <= 0:
            raise ValueError(
                "performance_opts.mapping_timeout_sec must be a positive number"
            )

    # 5. Build STAR Commands
    read_layout = config.get('read_layout', 'SE')
    
    # Run UMI
    if umi_bams:
        prefix_umi = os.path.join(out_dir, f"{project}.filtered.tagged.umi.")
        producer_args, producer_name = build_mapping_producer(
            umi_bams,
            umi_streams_raw_chunks,
            "umi",
            sys.executable or "python3",
            corrector_script,
            bc_bin_file,
            expect_id_file,
            samtools,
            drop_unassigned=drop_unassigned_bc,
            unused_stats_out=unused_stats_out if drop_unassigned_bc else None,
        )
        
        # STAR Command (Consumer)
        # --readFilesIn /dev/stdin
        misc_base = build_star_misc_base(
            star_index,
            star_threads,
            read_layout,
            index_has_sjdb,
            final_gtf,
            umi_read_len,
            samtools,
            samtools_view_threads,
        )
        cmd_umi = build_star_command(
            star_exec,
            misc_base,
            star_params,
            two_pass,
            prefix_umi,
        )
        
        star_started = time.perf_counter()
        run_star_pipe(
            producer_args,
            cmd_umi,
            timeout=mapping_timeout,
            producer_name=producer_name,
        )
        print(f"Mapping timing: UMI input + STAR ({time.perf_counter() - star_started:.2f}s)", flush=True)
        print("STAR UMI finished.")

    # Run Internal
    if internal_bams:
        prefix_int = os.path.join(out_dir, f"{project}.filtered.tagged.internal.")
        producer_args, producer_name = build_mapping_producer(
            internal_bams,
            internal_streams_raw_chunks,
            "internal",
            sys.executable or "python3",
            corrector_script,
            bc_bin_file,
            expect_id_file,
            samtools,
            drop_unassigned=drop_unassigned_bc,
            unused_stats_out=None,
        )
        
        # STAR Command
        misc_base = build_star_misc_base(
            star_index,
            star_threads,
            read_layout,
            index_has_sjdb,
            final_gtf,
            internal_read_len,
            samtools,
            samtools_view_threads,
        )
        cmd_int = build_star_command(
            star_exec,
            misc_base,
            star_params,
            two_pass,
            prefix_int,
        )
        
        star_started = time.perf_counter()
        run_star_pipe(
            producer_args,
            cmd_int,
            timeout=mapping_timeout,
            producer_name=producer_name,
        )
        print(f"Mapping timing: Internal input + STAR ({time.perf_counter() - star_started:.2f}s)", flush=True)
        print("STAR Internal finished.")
        


if __name__ == "__main__":
    main()
