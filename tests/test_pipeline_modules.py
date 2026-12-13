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

    def test_pipeline_timer_writes_structured_resources_tsv(self):
        from mfsflow.timer import PipelineTimer

        with tempfile.TemporaryDirectory() as directory:
            timing_path = Path(directory) / "logs" / "pipeline_timing.tsv"
            timer = PipelineTimer(str(timing_path), "P1")
            with timer.section("Filtering"):
                pass

            resources_path = Path(directory) / "logs" / "pipeline_resources.tsv"
            self.assertTrue(timing_path.is_file())
            self.assertTrue(resources_path.is_file())
            lines = resources_path.read_text(encoding="utf-8").splitlines()
            self.assertEqual(
                lines[0],
                "timestamp\tproject\tstage\tstatus\twall_sec\tcpu_user_sec\tcpu_sys_sec\trss_peak_mb\tstage_tree_rss_mb\tread_bytes\twrite_bytes\tavg_cpu_cores\tscope\tdetails",
            )
            fields = lines[1].split("\t")
            self.assertEqual(fields[1:4], ["P1", "Filtering", "ok"])
            self.assertGreaterEqual(float(fields[4]), 0.0)
            self.assertGreater(float(fields[7]), 0.0)

    def test_nested_resource_windows_share_sampler_and_keep_independent_peaks(self):
        from mfsflow import resource_monitor as monitor

        with mock.patch.object(Path, "exists", return_value=True), \
                mock.patch.object(monitor.threading, "Thread") as worker, \
                mock.patch.object(monitor, "_rss_kib", side_effect=[8192, 1024, 2048, 1024]), \
                mock.patch.object(monitor, "_disk_bytes", side_effect=[(0, 1), (1, 2), (3, 5), (5, 9)]):
            with monitor.sample_resources() as outer:
                with monitor.sample_resources() as inner:
                    pass
                worker.return_value.join.assert_not_called()
            worker.assert_called_once()
            worker.return_value.join.assert_called_once()
            self.assertEqual(inner, ["stage_tree_rss_mb=2.0", "read_bytes=2", "write_bytes=3"])
            self.assertEqual(outer, ["stage_tree_rss_mb=8.0", "read_bytes=5", "write_bytes=8"])

    def test_nested_command_scopes(self):
        import csv
        from mfsflow.commands import run_stage_cmd
        from mfsflow.timer import PipelineTimer

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            timer = PipelineTimer(root / "timing.tsv", "P1")
            with timer.section("Filtering"), (root / "log").open("w") as log:
                run_stage_cmd([sys.executable, "-c", "pass"], "filter", log, None, timer, log.name)
            with open(timer.resources_path) as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([row["scope"] for row in rows], ["command", "stage"])


if __name__ == "__main__":
    unittest.main()
