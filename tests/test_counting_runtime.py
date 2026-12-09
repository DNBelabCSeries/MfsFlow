from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest import mock

from mfsflow.counting_runtime import fused_thread_settings, resolve_fused_bam_sort
from mfsflow.memory_limits import job_memory_limit_mib


class CountingSortMemoryTests(unittest.TestCase):
    def test_auto_budget_uses_actual_sort_threads_and_respects_overrides(self):
        help_text = "ordered_parallel_counting bam_sort_memory_mb bam_sort_threads"
        with mock.patch("mfsflow.counting_runtime.job_memory_limit_mib", return_value=(65536, "Linux cgroup")) as limit:
            manual = fused_thread_settings({"bam_sort_memory_mb": 4096}, 30, True)
            self.assertEqual(resolve_fused_bam_sort(manual, help_text), {
                "threads": 15, "memory_mb_per_thread": 4096,
            })
            limit.assert_not_called()

            for options, total_threads, sort_threads, memory in (
                ({}, 30, 15, 2184),
                ({"max_dge_workers": 20}, 30, 10, 3276),
                ({"bam_sort_threads": 8}, 30, 8, 4096),
                ({"bam_sort_threads": 32}, 30, 30, 1092),
                ({}, 2, 0, 32768),
            ):
                with self.subTest(options=options, total_threads=total_threads):
                    settings = fused_thread_settings(options, total_threads, True)
                    self.assertEqual(resolve_fused_bam_sort(settings, help_text), {
                        "threads": sort_threads, "memory_mb_per_thread": memory,
                        "job_memory_limit_mib": 65536, "memory_source": "Linux cgroup",
                    })

            limit.return_value = (4096, "Linux cgroup")
            settings = fused_thread_settings({}, 30, True)
            self.assertEqual(resolve_fused_bam_sort(settings, help_text)["memory_mb_per_thread"], 136)

    def test_unknown_limit_or_older_accelerator_keeps_samtools_default(self):
        settings = fused_thread_settings({}, 30, True)
        with mock.patch("mfsflow.counting_runtime.job_memory_limit_mib", return_value=(None, None)) as limit:
            self.assertEqual(resolve_fused_bam_sort(settings, "reference_dictionary_validation"), {
                "threads": 30, "memory_mb_per_thread": None,
            })
            limit.assert_not_called()
            self.assertEqual(resolve_fused_bam_sort(settings, "ordered_parallel_counting bam_sort_memory_mb"), {
                "threads": 15, "memory_mb_per_thread": None,
            })

    def test_linux_cgroup_v2_parent_and_slurm_limits(self):
        with TemporaryDirectory() as directory:
            proc = Path(directory) / "proc"
            proc.mkdir()
            mount = Path(directory) / "with space"
            step = mount / "job_42/step"
            step.mkdir(parents=True)
            (proc / "cgroup").write_text("0::/slurm/job_42/step\n")
            escaped_mount = str(mount).replace(" ", r"\040")
            (proc / "mountinfo").write_text(f"32 25 0:31 /slurm {escaped_mount} ro - cgroup2 cgroup rw\n")
            (step / "memory.max").write_text("max\n")
            (step.parent / "memory.max").write_text(str(48 << 30))
            (mount / "memory.max").write_text(str(64 << 30))

            self.assertEqual(job_memory_limit_mib({}, proc), (49152, "Linux cgroup"))
            env = {"SLURM_JOB_ID": "42", "SLURM_MEM_PER_NODE": "32768"}
            self.assertEqual(job_memory_limit_mib(env, proc), (32768, "Slurm --mem"))
            (step / "memory.max").write_text(str(16 << 30))
            self.assertEqual(job_memory_limit_mib(env, proc), (16384, "Linux cgroup"))

    def test_unlimited_cgroup_v1_falls_back_to_slurm_per_task_allocation(self):
        with TemporaryDirectory() as directory:
            proc = Path(directory) / "proc"
            proc.mkdir()
            mount = Path(directory) / "memory"
            step = mount / "job_42"
            step.mkdir(parents=True)
            (proc / "cgroup").write_text("8:memory:/job_42\n5:cpu:/job_42\n")
            (proc / "mountinfo").write_text(f"32 25 0:31 / {mount} rw - cgroup cgroup rw,memory\n")
            (step / "memory.limit_in_bytes").write_text("9223372036854771712\n")
            self.assertEqual(job_memory_limit_mib({}, proc), (None, None))
            env = {"SLURM_JOB_ID": "42", "SLURM_MEM_PER_CPU": "2048", "SLURM_CPUS_PER_TASK": "8"}
            self.assertEqual(job_memory_limit_mib(env, proc), (16384, "Slurm --mem-per-cpu"))
            (mount / "memory.limit_in_bytes").write_text(str(8 << 30))
            self.assertEqual(job_memory_limit_mib(env, proc), (8192, "Linux cgroup"))
