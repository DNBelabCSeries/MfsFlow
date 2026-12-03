"""Compare original and fused MfsFlow outputs from identical STAR BAM inputs."""

import argparse
from collections import Counter
from contextlib import ExitStack
import gzip
from itertools import islice, zip_longest
from pathlib import Path

import pysam


def read_bam(path, tags, primary_only):
    alignments = Counter()
    assignments = Counter()
    with pysam.AlignmentFile(path, "rb", check_sq=False) as bam:
        for record in bam.fetch(until_eof=True):
            key = (
                record.query_name, record.flag, record.reference_name,
                record.reference_start, record.cigarstring,
                record.next_reference_name, record.next_reference_start,
            )
            alignments[key] += 1
            if primary_only and (record.is_secondary or record.is_supplementary):
                continue
            assignment = tuple(record.get_tag(tag) if record.has_tag(tag) else None for tag in tags)
            assignments[key, assignment] += 1
    return alignments, assignments


def compare_counts(label, expected, actual, limit):
    if expected == actual:
        print(f"{label}: matched {expected.total()} records")
        return True
    for direction, diff in (("baseline only", expected - actual), ("candidate only", actual - expected)):
        print(f"{label}, {direction}: {diff.total()} records")
        for key, count in islice(diff.items(), max(0, limit)):
            print(f"  {count} × {key}")
    return False


def mex_files(directory):
    return {
        path.relative_to(directory): path
        for filename in ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz")
        for path in directory.glob(f"*/{filename}")
    }


def compare_mex(expected_dir, actual_dir):
    expected, actual = mex_files(expected_dir), mex_files(actual_dir)
    if not expected or expected.keys() != actual.keys():
        print(f"MEX file lists differ or are empty: {expected.keys() ^ actual.keys()}")
        return False
    passed = True
    for relative, expected_file in sorted(expected.items()):
        with ExitStack() as stack:
            left = stack.enter_context(gzip.open(expected_file, "rt", encoding="utf-8"))
            right = stack.enter_context(gzip.open(actual[relative], "rt", encoding="utf-8"))
            # Both MfsFlow backends write deterministic axes and coordinates.
            if relative.name == "matrix.mtx.gz":
                left = (line for line in left if not line.startswith("%"))
                right = (line for line in right if not line.startswith("%"))
            for row, (original, fused) in enumerate(zip_longest(left, right), start=1):
                if original != fused:
                    print(f"{relative}, row {row}: {original!r} vs {fused!r}")
                    passed = False
                    break
    if passed:
        print(f"MEX: matched {len(expected)} decompressed files")
    return passed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline_bam", type=Path)
    parser.add_argument("candidate_bam", type=Path)
    parser.add_argument("--baseline-expression", type=Path)
    parser.add_argument("--candidate-expression", type=Path)
    parser.add_argument("--tags", nargs="+", default=["GX", "RE", "UB"])
    parser.add_argument("--all-assignment-tags", action="store_true",
                        help="Also compare requested tags on secondary and supplementary records")
    parser.add_argument("--limit", type=int, default=10)
    args = parser.parse_args()
    if bool(args.baseline_expression) != bool(args.candidate_expression):
        parser.error("specify both expression directories to compare matrices")
    expected, expected_tags = read_bam(args.baseline_bam, args.tags, not args.all_assignment_tags)
    actual, actual_tags = read_bam(args.candidate_bam, args.tags, not args.all_assignment_tags)
    records_ok = compare_counts("BAM record identities", expected, actual, args.limit)
    tags_ok = compare_counts("BAM tags " + ",".join(args.tags), expected_tags, actual_tags, args.limit)
    mex_ok = not args.baseline_expression or compare_mex(args.baseline_expression, args.candidate_expression)
    return 0 if records_ok and tags_ok and mex_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
