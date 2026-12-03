"""Prepare an MfsFlow reference and build its STAR genome index."""

import argparse
import gzip
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

from mfsflow.tool_runtime import resolve_bundled_tool

_GENE_ID = re.compile(r'(?:^|;)\s*gene_id\s+"[^"]+"')
_TRANSCRIPT_ID = re.compile(r'(?:^|;)\s*transcript_id\s+"[^"]+"')


def _open_reference(path):
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    return opener(path, "rt", encoding="utf-8")


def _copy_fasta(source, destination):
    lengths = {}
    contig = None
    with _open_reference(source) as fasta, destination.open("w", encoding="utf-8") as out:
        for line_number, line in enumerate(fasta, 1):
            text = line.strip()
            if not text:
                continue
            if text.startswith(">"):
                parts = text[1:].split(maxsplit=1)
                if not parts or parts[0] in lengths:
                    raise ValueError(f"{source}:{line_number}: missing or duplicate FASTA sequence name")
                contig = parts[0]
                lengths[contig] = 0
            else:
                if contig is None:
                    raise ValueError(f"{source}:{line_number}: FASTA sequence precedes its header")
                text = "".join(text.split())
                lengths[contig] += len(text)
            out.write(text + "\n")
    if not lengths:
        raise ValueError(f"{source}: FASTA contains no sequences")
    empty = [name for name, length in lengths.items() if length == 0]
    if empty:
        raise ValueError(f"{source}: FASTA contains empty sequences: {', '.join(empty[:10])}")
    return lengths


def _copy_gtf(source, destination, lengths):
    exons = 0
    missing_contigs = set()
    with _open_reference(source) as gtf, destination.open("w", encoding="utf-8") as out:
        for line_number, line in enumerate(gtf, 1):
            text = line.rstrip("\r\n")
            if not text.strip() or text.startswith("#"):
                out.write(text + "\n")
                continue
            fields = text.split("\t")
            if len(fields) != 9:
                raise ValueError(f"{source}:{line_number}: expected nine tab-separated GTF fields")
            if fields[2] == "exon":
                exons += 1
                if not _GENE_ID.search(fields[8]) or not _TRANSCRIPT_ID.search(fields[8]):
                    raise ValueError(f"{source}:{line_number}: exon requires gene_id and transcript_id")
                try:
                    start, end = int(fields[3]), int(fields[4])
                except ValueError as exc:
                    raise ValueError(f"{source}:{line_number}: invalid exon coordinates") from exc
                contig = fields[0]
                if contig not in lengths:
                    missing_contigs.add(contig)
                if start < 1 or end < start or (contig in lengths and end > lengths[contig]):
                    raise ValueError(f"{source}:{line_number}: exon interval is outside its reference sequence")
            out.write(text + "\n")
    if not exons:
        raise ValueError(f"{source}: GTF contains no exon records")
    if missing_contigs:
        examples = ", ".join(sorted(missing_contigs)[:10])
        raise ValueError(f"{source}: {len(missing_contigs)} GTF exon contig(s) absent from the FASTA: {examples}")


def build_reference(fasta, gtf, outdir, star, threads, overhang, ram_limit=None):
    from mfsflow.preflight import check_reference_integrity

    fasta, gtf = fasta.expanduser().resolve(), gtf.expanduser().resolve()
    outdir = Path(os.path.abspath(outdir.expanduser()))
    if os.path.lexists(outdir):
        raise FileExistsError(f"Reference output already exists: {outdir}")
    outdir.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=f".{outdir.name}.mkref-", dir=outdir.parent) as temp:
        staging = Path(temp) / "reference"
        staging.mkdir()
        for directory in ("fasta", "genes", "star"):
            (staging / directory).mkdir()
        lengths = _copy_fasta(fasta, staging / "fasta/genome.fa")
        _copy_gtf(gtf, staging / "genes/genes.gtf", lengths)
        bases = sum(lengths.values())
        sa_bases = max(1, min(14, int(math.log2(bases) / 2 - 1)))
        bin_bits = max(1, min(18, int(math.log2(max(bases / len(lengths), overhang + 1)))))
        command = [
            star, "--runMode", "genomeGenerate",
            "--runThreadN", str(threads),
            "--genomeDir", "star",
            "--genomeFastaFiles", "fasta/genome.fa",
            "--sjdbGTFfile", "genes/genes.gtf",
            "--sjdbOverhang", str(overhang),
            "--genomeSAindexNbases", str(sa_bases),
            "--genomeChrBinNbits", str(bin_bits),
            "--outFileNamePrefix", "star/",
        ]
        if ram_limit is not None:
            command.extend(["--limitGenomeGenerateRAM", str(ram_limit)])
        subprocess.run(command, cwd=staging, check=True)
        check_reference_integrity({"reference": {
            "STAR_index": str(staging / "star"),
            "GTF_file": str(staging / "genes/genes.gtf"),
        }})
        if os.path.lexists(outdir):
            raise FileExistsError(f"Reference output already exists: {outdir}")
        staging.rename(outdir)
    return outdir


def _positive(value):
    try:
        number = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("expected a positive integer") from exc
    if number < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return number


def main(argv):
    parser = argparse.ArgumentParser(prog="mfsflow mkref", description="Build an MfsFlow reference with STAR.")
    parser.add_argument("--fasta", type=Path, required=True, help="Genome FASTA (plain or gzip)")
    parser.add_argument("--gtf", type=Path, required=True, help="Gene annotation GTF (plain or gzip)")
    parser.add_argument("--outdir", type=Path, required=True, help="New reference directory")
    parser.add_argument("--threads", type=_positive, default=4, help="STAR threads (default: 4)")
    splice = parser.add_mutually_exclusive_group()
    splice.add_argument("--read-length", type=_positive, help="Aligned mate length; STAR overhang is length minus one")
    splice.add_argument("--sjdb-overhang", type=_positive, help="STAR junction overhang (default: 100)")
    parser.add_argument("--limit-genome-generate-ram", type=_positive, metavar="BYTES", help="STAR index-build RAM limit in bytes")
    parser.add_argument("--star", metavar="EXECUTABLE", help="Path or command name for STAR")
    args = parser.parse_args(argv)
    if args.read_length == 1:
        parser.error("--read-length must be >= 2")
    overhang = args.read_length - 1 if args.read_length else (args.sjdb_overhang or 100)
    try:
        candidate = args.star or resolve_bundled_tool("STAR", Path(__file__).resolve().parent)
        star = shutil.which(os.path.expanduser(candidate))
        if not star:
            raise RuntimeError("STAR executable not found. Pass its path with --star.")
        outdir = build_reference(
            args.fasta, args.gtf, args.outdir, str(Path(star).absolute()),
            args.threads, overhang, args.limit_genome_generate_ram,
        )
    except subprocess.CalledProcessError as exc:
        parser.exit(1, f"{parser.prog}: STAR genomeGenerate exited with status {exc.returncode}\n")
    except (OSError, EOFError, ValueError, RuntimeError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    print(f"Reference ready: {outdir}")
    print(f"Use this directory with --genomeDir: {outdir}")
