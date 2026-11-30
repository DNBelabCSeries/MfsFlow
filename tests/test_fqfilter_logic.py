import io
import os
import sys
import unittest

from mfsflow.scripts.fqfilter import (
    extract_seq,
    fastq_iter,
    hamming_distance,
    iter_synchronized_fastq,
    parse_definition,
    rollup_q30_totals,
)


class FqfilterLogicTests(unittest.TestCase):
    def test_parse_definition_supports_multiple_ranges(self):
        self.assertEqual(
            parse_definition("BC(1-4,9-10);UMI(5-8);cDNA(11-20)"),
            {
                "BC": [(0, 4), (8, 10)],
                "UMI": [(4, 8)],
                "cDNA": [(10, 20)],
            },
        )

    def test_smartseq3_no_pattern_keeps_full_read_as_cdna(self):
        definition = {
            "UMI": [(0, 10)],
            "cDNA": [(10, 20)],
        }
        bc, bc_q, umi, umi_q, cdna, cdna_q = extract_seq(
            b"ACGTACGTACGTACGTACGT",
            b"IIIIIIIIIIIIIIIIIIII",
            definition,
            ss3_no_pattern=True,
        )
        self.assertEqual(bc, b"")
        self.assertEqual(bc_q, b"")
        self.assertEqual(umi, b"")
        self.assertEqual(umi_q, b"")
        self.assertEqual(cdna, b"ACGTACGTACGTACGTACGT")
        self.assertEqual(cdna_q, b"IIIIIIIIIIIIIIIIIIII")

    def test_smartseq3_pattern_hamming_limit(self):
        self.assertEqual(hamming_distance(b"ATTGCGCAATG", b"ATTGCGCAATA", limit=1), 1)
        self.assertEqual(hamming_distance(b"ATTGCGCAATG", b"TTTGCGCAATA", limit=1), 2)

    def test_fastq_iter_rejects_incomplete_record(self):
        handle = io.BytesIO(b"@read1\nACGT\n+\n")
        with self.assertRaisesRegex(ValueError, "Incomplete FASTQ record 1"):
            list(fastq_iter(handle, "R1.fastq"))

    def test_fastq_iter_rejects_sequence_quality_length_mismatch(self):
        handle = io.BytesIO(b"@read1\nACGT\n+\nIII\n")
        with self.assertRaisesRegex(ValueError, "SEQ/QUAL length mismatch"):
            list(fastq_iter(handle, "R1.fastq"))

    def test_synchronized_fastq_rejects_unequal_mate_counts(self):
        r1 = io.BytesIO(b"@read1/1\nACGT\n+\nIIII\n@read2/1\nACGT\n+\nIIII\n")
        r2 = io.BytesIO(b"@read1/2\nACGT\n+\nIIII\n")
        with self.assertRaisesRegex(ValueError, "FASTQ mate count mismatch at record 2"):
            list(iter_synchronized_fastq([r1, r2], ["R1.fastq", "R2.fastq"]))

    def test_synchronized_fastq_rejects_mismatched_mate_ids(self):
        r1 = io.BytesIO(b"@read1/1\nACGT\n+\nIIII\n")
        r2 = io.BytesIO(b"@other/2\nACGT\n+\nIIII\n")
        with self.assertRaisesRegex(ValueError, "FASTQ mate ID mismatch"):
            list(iter_synchronized_fastq([r1, r2], ["R1.fastq", "R2.fastq"]))

    def test_rollup_q30_totals_sums_mate_categories(self):
        stats = {
            "R1": (100, 90),
            "R2": (100, 80),
            "R1_BC": (20, 18),
            "R2_BC": (20, 16),
            "R1_UMI": (10, 9),
            "R2_UMI": (0, 0),
            "R1_cDNA": (70, 63),
            "R2_cDNA": (80, 64),
        }
        rolled = rollup_q30_totals(stats)
        self.assertEqual(rolled["BC"], (40, 34))
        self.assertEqual(rolled["UMI"], (10, 9))
        self.assertEqual(rolled["cDNA"], (150, 127))

    def test_build_rust_fqfilter_spec_and_resolve_mfs_accel(self):
        import tempfile
        from mfsflow.stages.filtering import _build_rust_fqfilter_spec
        from mfsflow.tool_runtime import resolve_mfs_accel

        with tempfile.TemporaryDirectory() as tmpdir:
            r1 = os.path.join(tmpdir, "sample_R1.part_001")
            r2 = os.path.join(tmpdir, "sample_R2.part_001")
            for p in (r1, r2):
                with open(p, "w", encoding="utf-8") as handle:
                    handle.write("@r1\nACGT\n+\nIIII\n")

            cfg = {
                "sequence_files": {
                    "file1": {
                        "name": "/data/sample_R1.fastq.gz",
                        "base_definition": ["UMI(12-21)", "cDNA(22-100)"],
                        "find_pattern": "ATTGCGCAATG;1",
                    },
                    "file2": {
                        "name": "/data/sample_R2.fastq.gz",
                        "base_definition": ["cDNA(1-80)", "BC(81-100)"],
                    },
                },
                "filter_cutoffs": {
                    "BC_filter": {"num_bases": 4, "phred": 5},
                    "UMI_filter": {"num_bases": 3, "phred": 5},
                },
            }
            spec = _build_rust_fqfilter_spec(cfg, ".part_001", tmpdir, "proj")
            self.assertEqual(spec["groups"], [{"files": [r1, r2], "fixed_bc": None}])
            self.assertEqual(spec["base_definitions"][0]["UMI"], [[11, 21]])
            self.assertEqual(spec["patterns"][0], {"seq": "ATTGCGCAATG", "max_mm": 1})
            self.assertIsNone(spec["patterns"][1])
            self.assertEqual(spec["bc_filter"], [4, 5])

            fake_bin = os.path.join(tmpdir, "mfs-accel")
            with open(fake_bin, "wb") as handle:
                handle.write(b"#!/bin/sh\n")
            os.chmod(fake_bin, 0o755)
            self.assertEqual(resolve_mfs_accel({"mfs_accel_exec": fake_bin}), fake_bin)

    def test_build_rust_streaming_fqfilter_spec_builds_sharded_outputs(self):
        import tempfile
        from mfsflow.stages.filtering import _build_rust_streaming_fqfilter_spec

        with tempfile.TemporaryDirectory() as tmpdir:
            r1 = os.path.join(tmpdir, "sample_R1.fastq.gz")
            r2 = os.path.join(tmpdir, "sample_R2.fastq.gz")
            for p in (r1, r2):
                with open(p, "wb") as handle:
                    handle.write(b"FASTQ")

            cfg = {
                "sequence_files": {
                    "file1": {"name": r1, "base_definition": ["cDNA(1-50)"]},
                    "file2": {"name": r2, "base_definition": ["cDNA(1-50)", "BC(51-70)"]},
                },
                "filter_cutoffs": {
                    "BC_filter": {"num_bases": 4, "phred": 5},
                    "UMI_filter": {"num_bases": 3, "phred": 5},
                },
            }
            spec = _build_rust_streaming_fqfilter_spec(
                cfg, [".part_001", ".part_002"], tmpdir, "proj", threads=8
            )
            self.assertEqual(spec["threads"], 8)
            self.assertEqual(len(spec["out_bams"]), 2)
            self.assertTrue(spec["out_bams"][0].endswith("proj.part_001.raw.tagged.bam"))
            self.assertTrue(spec["out_bams"][1].endswith("proj.part_002.raw.tagged.bam"))


if __name__ == "__main__":
    unittest.main()
