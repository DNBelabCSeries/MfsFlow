import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

try:
    import yaml  # noqa: F401
except ModuleNotFoundError:
    sys.modules["yaml"] = mock.Mock()

from mfsflow.config.serialization import load_run_config
from mfsflow.pipeline_modules import _parallel_pair_command, _split_job_budget, merge_bam_stats


class PipelineModuleSchedulingTests(unittest.TestCase):
    def test_layout_uses_paired_bit_after_empty_bam_shard(self):
        try:
            import pysam
        except ImportError:
            self.skipTest("requires pysam")
        header = {"HD": {"VN": "1.6"}}
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            with pysam.AlignmentFile(root / "sample.part_001.raw.tagged.bam", "wb", header=header):
                pass
            bam = root / "sample.part_002.raw.tagged.bam"
            config = root / "run.yaml"
            for flag, expected in ((20, "SE"), (77, "PE")):
                with self.subTest(flag=flag):
                    config.write_text("read_layout: unknown\n")
                    with pysam.AlignmentFile(bam, "wb", header=header) as writer:
                        record = pysam.AlignedSegment()
                        record.query_name = "sample"
                        record.flag = flag
                        record.query_sequence = "ACGT"
                        writer.write(record)
                    self.assertEqual(merge_bam_stats(root, "sample", root, config, "samtools"), expected)
                    self.assertEqual(load_run_config(config)["read_layout"], expected)

    def test_gnu_split_budget_accounts_for_stream_count(self):
        self.assertEqual(_split_job_budget(20, ["R1.fq"]), 20)
        self.assertEqual(_split_job_budget(20, ["R1.fq.gz"]), 10)
        self.assertEqual(
            _split_job_budget(20, ["R1.fq", "R2.fq"], paired=True),
            10,
        )
        self.assertEqual(
            _split_job_budget(20, ["R1.fq.gz", "R2.fq.gz"], paired=True),
            10,
        )

    def test_seqkit_budget_is_bounded_by_assigned_threads(self):
        self.assertEqual(
            _split_job_budget(
                20,
                ["R1.fq.gz", "R2.fq.gz"],
                paired=True,
                use_seqkit=True,
            ),
            20,
        )

    def test_parallel_pair_command_waits_for_both_mates(self):
        command = _parallel_pair_command("split-r1", "split-r2")
        self.assertIn("(split-r1) &", command)
        self.assertIn("(split-r2) &", command)
        self.assertIn("wait $mfsflow_r1", command)
        self.assertIn("wait $mfsflow_r2", command)
        self.assertIn("mfsflow_s1", command)
        self.assertIn("mfsflow_s2", command)


if __name__ == "__main__":
    unittest.main()
