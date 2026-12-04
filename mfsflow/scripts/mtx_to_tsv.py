"""Export a 10x-style gene count matrix as count, FPKM, and TPM tables."""

import argparse
from collections import defaultdict
from contextlib import ExitStack
import errno
import gzip
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import numpy as np
from scipy.io import mmread
from scipy.sparse import issparse

from mfsflow.scripts.run_featurecounts import _merge_intervals


GENE_ID = re.compile(r'(?:^|;)\s*gene_id\s+"([^";]+)"')
OUTPUTS = ("count.tsv", "fpkm.tsv", "tpm.tsv")


def _find_file(directory, *names):
    for name in names:
        for suffix in (".gz", ""):
            path = directory / (name + suffix)
            if path.is_file():
                return path
    raise FileNotFoundError(f"{directory}: missing {' or '.join(names)} (plain or gzip)")


def _open_text(path):
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    return opener(path, "rt", encoding="utf-8")


def _read_labels(path):
    with _open_text(path) as source:
        rows = [line.rstrip("\r\n").split("\t") for line in source]
    ids = [row[0] for row in rows]
    if any(not value.strip() for value in ids):
        raise ValueError(f"{path}: empty ID in the first column")
    if len(set(ids)) != len(ids):
        raise ValueError(f"{path}: duplicate IDs in the first column")
    return rows


def _exon_lengths(gtf, gene_ids):
    intervals = defaultdict(list)
    with _open_text(gtf) as source:
        for line_number, line in enumerate(source, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{gtf}:{line_number}: expected nine GTF columns")
            if fields[2] != "exon":
                continue
            match = GENE_ID.search(fields[8])
            if not match:
                raise ValueError(f"{gtf}:{line_number}: exon is missing gene_id")
            gene_id = match[1]
            if gene_id not in gene_ids:
                continue
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError as exc:
                raise ValueError(f"{gtf}:{line_number}: invalid exon coordinates") from exc
            if start < 1 or end < start:
                raise ValueError(f"{gtf}:{line_number}: invalid exon interval {start}-{end}")
            intervals[gene_id, fields[0], fields[6]].append((start, end))

    lengths = defaultdict(int)
    for (gene_id, _, _), exons in intervals.items():
        lengths[gene_id] += sum(end - start + 1 for start, end in _merge_intervals(exons))
    return lengths


def _read_counts(path, shape):
    counts = mmread(str(path))
    if not issparse(counts) or counts.shape != shape:
        raise ValueError(f"{path}: expected a sparse matrix of shape {shape}, got {counts.shape}")
    values = counts.data
    if values.dtype.kind not in "iuf" or np.any(values < 0) or not np.all(np.isfinite(values)):
        raise ValueError(f"{path}: counts must be finite nonnegative integers")
    if values.dtype.kind == "f" and (np.any(values >= 2**63) or np.any(values != np.floor(values))):
        raise ValueError(f"{path}: counts must be representable as 64-bit integers")
    if values.dtype.kind == "u" and np.any(values > np.iinfo(np.int64).max):
        raise ValueError(f"{path}: counts must be representable as 64-bit integers")
    counts = counts.astype(np.int64, copy=False).tocsr()
    counts.eliminate_zeros()
    return counts


def _write_tables(paths, counts, features, barcodes, lengths):
    # Derive the two per-barcode denominators from nonzero entries only.
    library_totals = np.asarray(counts.sum(axis=0, dtype=np.float64)).ravel()
    rpk_totals = np.zeros(len(barcodes))
    for row, length in enumerate(lengths):
        start, end = counts.indptr[row:row + 2]
        if start != end:
            rpk_totals[counts.indices[start:end]] += counts.data[start:end] * (1000.0 / length)

    fpkm_scale = np.zeros(len(barcodes))
    tpm_scale = np.zeros(len(barcodes))
    np.divide(1e6, library_totals, out=fpkm_scale, where=library_totals > 0)
    np.divide(1e6, rpk_totals, out=tpm_scale, where=rpk_totals > 0)

    zero_tail = ("\t" + "\t".join(["0"] * len(barcodes)) if barcodes else "") + "\n"
    with ExitStack() as stack:
        outputs = [stack.enter_context(path.open("w", encoding="utf-8", newline="\n")) for path in paths]
        header = "\t".join(["gene_id", "gene_name", *barcodes]) + "\n"
        for out in outputs:
            out.write(header)
        for row, (gene_id, name) in enumerate(features):
            start, end = counts.indptr[row:row + 2]
            if start == end:
                zero_line = f"{gene_id}\t{name}{zero_tail}"
                for out in outputs:
                    out.write(zero_line)
                continue
            raw, fpkm, tpm = (["0"] * len(barcodes) for _ in outputs)
            per_kb = 1000.0 / lengths[row]
            for col, value in zip(counts.indices[start:end], counts.data[start:end]):
                raw[col] = str(value)
                rpk = value * per_kb
                fpkm[col] = format(rpk * fpkm_scale[col], ".10g")
                tpm[col] = format(rpk * tpm_scale[col], ".10g")
            for out, values in zip(outputs, (raw, fpkm, tpm)):
                out.write("\t".join([gene_id, name, *values]) + "\n")


def export_tables(matrix_dir, gtf, outdir):
    matrix = _find_file(matrix_dir, "matrix.mtx")
    feature_path = _find_file(matrix_dir, "features.tsv", "genes.tsv")
    barcode_path = _find_file(matrix_dir, "barcodes.tsv")
    feature_rows = _read_labels(feature_path)
    if any(len(row) >= 3 and row[2] != "Gene Expression" for row in feature_rows):
        raise ValueError(f"{feature_path}: only Gene Expression features are supported")
    features = [
        (row[0], row[1].strip() if len(row) >= 2 and row[1].strip() else row[0])
        for row in feature_rows
    ]
    barcodes = [row[0] for row in _read_labels(barcode_path)]
    counts = _read_counts(matrix, (len(features), len(barcodes)))
    by_gene = _exon_lengths(gtf, {gene_id for gene_id, _ in features})
    lengths = [by_gene[gene_id] for gene_id, _ in features]
    missing = [
        gene_id for row, (gene_id, _) in enumerate(features)
        if not lengths[row] and counts.indptr[row] != counts.indptr[row + 1]
    ]
    if missing:
        examples = ", ".join(missing[:10])
        raise ValueError(f"{gtf}: no exons for {len(missing)} gene(s) with counts: {examples}")

    output_paths = [outdir / name for name in OUTPUTS]
    for path in output_paths:
        if path.exists() or path.is_symlink():
            raise FileExistsError(f"Output already exists: {path}")
    outdir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".mtx-to-tsv-", dir=outdir) as workdir:
        staged_paths = [Path(workdir) / name for name in OUTPUTS]
        _write_tables(staged_paths, counts, features, barcodes, lengths)
        published = []
        try:
            for staged, final in zip(staged_paths, output_paths):
                # Link within the output filesystem without replacing a concurrent export.
                try:
                    os.link(staged, final)
                except OSError as exc:
                    if exc.errno not in (errno.EPERM, errno.EOPNOTSUPP, errno.EXDEV):
                        raise
                    if final.exists() or final.is_symlink():
                        raise FileExistsError(f"Output already exists: {final}") from exc
                    os.replace(staged, final)
                published.append(final)
        except OSError:
            for path in published:
                path.unlink()
            raise


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Export a gene-by-barcode MEX matrix to count.tsv, fpkm.tsv, and tpm.tsv.",
        epilog="Use a fragment-count matrix (e.g. MfsFlow exon.read) for conventional FPKM/TPM.",
    )
    parser.add_argument("--matrix-dir", type=Path, required=True, help="Directory with MTX, features/genes, and barcodes")
    parser.add_argument("--gtf", type=Path, required=True, help="Matching GTF used to calculate exon-union lengths (plain or gzip)")
    parser.add_argument("--outdir", type=Path, required=True, help="Directory for the three output TSV files")
    args = parser.parse_args(argv)
    try:
        export_tables(args.matrix_dir, args.gtf, args.outdir)
    except (OSError, EOFError, ValueError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
