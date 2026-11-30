"""
BC tag correction for BAM files in standalone script execution.

This module corrects barcode tags in BAM files using barcode maps and ID maps,
enabling accurate cell identification and UMI deduplication in single-cell
RNA sequencing data processing.
"""

import argparse
import json
import os
import sys
import tempfile
try:
    import pysam
except ImportError:
    sys.stderr.write("Error: pysam module is required for this script. Please install it (pip install pysam).\n")
    sys.exit(1)

try:
    from mfsflow.scripts.barcode_corrector import correct_read_barcode, load_bc_map, load_id_map
    from mfsflow.scripts.read_utils import is_pair_representative
except ImportError:
    from barcode_corrector import correct_read_barcode, load_bc_map, load_id_map
    from read_utils import is_pair_representative


def _open_fast_bam_writer(path, header):
    """Open a BAM writer at low compression level for temporary chunks."""
    try:
        return pysam.AlignmentFile(path, "wb", header=header, format_options=[b"level=1"])
    except (TypeError, ValueError):
        return pysam.AlignmentFile(path, "wb", header=header)


def _write_json_atomic(path, payload):
    directory = os.path.dirname(os.path.abspath(path)) or "."
    os.makedirs(directory, exist_ok=True)
    fd, tmp_path = tempfile.mkstemp(
        prefix=f".{os.path.basename(path)}.",
        suffix=".tmp",
        dir=directory,
    )
    os.close(fd)
    try:
        with open(tmp_path, "w", encoding="utf-8") as handle:
            json.dump(payload, handle)
        os.replace(tmp_path, path)
    finally:
        if os.path.exists(tmp_path):
            os.unlink(tmp_path)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Correct BC tags and split UMI/internal BAM records."
    )
    parser.add_argument("in_bam", help="Input raw tagged BAM")
    parser.add_argument("out_bam_umi", help="Output UMI BAM")
    parser.add_argument("out_bam_internal", help="Output internal BAM")
    parser.add_argument("binmap", help="BC binning map or /dev/null")
    parser.add_argument("id_map_file", nargs="?", default="", help="Expected ID barcode map")
    parser.add_argument(
        "--drop-unassigned",
        action="store_true",
        help="Drop reads without a matched well_id instead of writing them to UMI BAM",
    )
    parser.add_argument(
        "--unused-stats-out",
        default=None,
        help="Optional JSON path to record dropped Unused BC pair counts",
    )
    args = parser.parse_args(argv)

    in_bam = args.in_bam
    out_bam_umi = args.out_bam_umi
    out_bam_internal = args.out_bam_internal
    binmap = args.binmap
    id_map_file = args.id_map_file
    drop_unassigned = bool(args.drop_unassigned)

    print(f"Loading maps... (BCbinmap: {bool(binmap)}, ID_Map: {bool(id_map_file)})")
    bc_map = load_bc_map(binmap)
    id_map = {}
    internal_bcs = set()
    if id_map_file:
        # strict: a missing/corrupt ID map must abort, otherwise every CB tag
        # would be silently wiped and 100% of reads would end up as Unused BC.
        id_map, internal_bcs = load_id_map(id_map_file, strict=True)
        if not id_map:
            sys.stderr.write(
                f"Error: ID map file loaded but contained no mappings: {id_map_file}\n"
            )
            sys.exit(1)
        print(f"Loaded {len(id_map)} ID mappings and {len(internal_bcs)} internal barcodes.")

    unused_bc_reads = 0

    # Open BAM files using context managers for proper resource cleanup
    with pysam.AlignmentFile(in_bam, "rb", check_sq=False) as infile:
        # Prepare header
        header = infile.header.to_dict()
        pg_entry = {
            'ID': 'MfsFlow-correct_BCtag',
            'PN': 'MfsFlow-correct_BCtag',
            'VN': '3.0-pysam-mgi-custom',
            'CL': 'python3 ' + ' '.join(sys.argv)
        }
        if 'PG' in header:
            header['PG'].append(pg_entry)
        else:
            header['PG'] = [pg_entry]

        with _open_fast_bam_writer(out_bam_umi, header) as outfile_umi, \
             _open_fast_bam_writer(out_bam_internal, header) as outfile_int:

            processed = 0

            for read in infile:
                processed += 1
                if processed % 1000000 == 0:
                    print(f"Processed {processed} reads...", flush=True)

                try:
                    correction = correct_read_barcode(
                        read,
                        bc_map,
                        id_map,
                        internal_bcs,
                        skip_unassigned_adjustment=drop_unassigned,
                    )
                    if drop_unassigned and (correction is None or not correction.well_id):
                        if is_pair_representative(read):
                            unused_bc_reads += 1
                        continue

                    if correction is None:
                        outfile_umi.write(read)
                        continue

                    if correction.is_internal:
                        outfile_int.write(read)
                    else:
                        outfile_umi.write(read)

                except Exception as e:
                    # sys.stderr.write(f"Warning: error processing read {read.query_name}: {e}\n")
                    # Write error reads to UMI as safe fallback
                    outfile_umi.write(read)

    if args.unused_stats_out:
        _write_json_atomic(args.unused_stats_out, {"unused_bc_reads": unused_bc_reads})

if __name__ == "__main__":
    main()
