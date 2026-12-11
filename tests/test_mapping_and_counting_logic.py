from contextlib import redirect_stderr
from io import StringIO
import os
import gzip
import subprocess
import tempfile
import unittest
import sys
import json
import collections
from types import SimpleNamespace
from unittest import mock

from mfsflow.scripts.mapping_analysis import (
    build_mapping_producer,
    build_star_command,
    build_star_misc_base,
    mapping_star_parameters,
    mapping_thread_budget,
    main as mapping_main,
    run_star_pipe,
    setup_gtf,
)
from mfsflow.scripts.dge_utils import (
    balance_reference_chunks,
    partition_contiguous_references,
    summarize_exon_intron_counts,
)
from mfsflow.scripts.dge_analysis import (
    _index_bam,
    _prepare_indexed_bam,
    write_corrected_bam_parallel,
)
from mfsflow.scripts.read_utils import is_pair_representative
from mfsflow.scripts.run_featurecounts import (
    _best_intron_assignment,
    _samtools_postprocess_pipe,
    _config_bool,
    _effective_intron_is_reverse,
    _fragment_introns,
    _load_prefiltered_unused_bc_reads,
    _resolve_mfs_accel,
    build_featurecounts_cmd,
    normalize_read_category,
    resolve_counting_strand_modes,
    run_parallel_fc_postprocessing,
    run_rust_fc_postprocessing,
    should_count_read,
    update_read_stats,
)
from mfsflow.path_layout import stage_state_dir
from mfsflow.scripts.run_fused_count_dge import build_fused_count_dge_spec
from mfsflow.stages.counting import run_counting_stage
from mfsflow.stages.mapping import run_mapping_stage


class MappingAndCountingLogicTests(unittest.TestCase):
    def test_mapping_tuning_respects_explicit_thread_budget_and_star_constraints(self):
        self.assertEqual(mapping_thread_budget(24), (24, 4))
        self.assertEqual(mapping_thread_budget(24, 7), (16, 7))
        self.assertEqual(mapping_thread_budget(2, 20), (1, 0))
        with self.assertRaisesRegex(ValueError, "nonnegative"):
            mapping_thread_budget(24, -1)
        self.assertEqual(
            mapping_star_parameters("--outSAMmultNmax 1", "", "LoadAndKeep", True, False),
            ["--outSAMmultNmax", "1", "--genomeLoad", "LoadAndKeep"],
        )
        for extra, fasta, embedded, two_pass in (
            ("", "", False, False),
            ("", "", True, True),
            ("--sjdbGTFfile custom.gtf", "", True, False),
            ("--sjdbGTFfile=custom.gtf", "", True, False),
            ("--sjdbFileChrStartEnd=extra.tab", "", True, False),
            ("--twopassMode=Basic", "", True, False),
            ("", "--genomeFastaFiles spike.fa", True, False),
        ):
            with self.subTest(extra=extra, fasta=fasta, embedded=embedded, two_pass=two_pass):
                with self.assertRaisesRegex(ValueError, "requires"):
                    mapping_star_parameters(extra, fasta, "LoadAndKeep", embedded, two_pass)
        for option in ("--genomeLoad Remove", "--genomeLoad=Remove"):
            with self.subTest(option=option), self.assertRaisesRegex(ValueError, "one place"):
                mapping_star_parameters(option, "", "LoadAndKeep", True, False)

    def test_mapping_cli_reports_invalid_star_configuration_before_read_length_detection(self):
        with tempfile.TemporaryDirectory() as root:
            bam = os.path.join(root, "umi.bam")
            expect = os.path.join(root, "expect.tsv")
            for path in (bam, expect):
                open(path, "w").close()
            args = ["mapping_analysis.py", "run.yaml", "--umi_bam", bam, "--expect_id_file", expect]
            config = {
                "project": "sample", "out_dir": root, "STAR_exec": sys.executable,
                "reference": {"STAR_index": root, "additional_STAR_params": "--genomeLoad=Remove"},
                "performance_opts": {"star_genome_load": "LoadAndKeep"}, "counting_opts": {},
            }
            stderr = StringIO()
            with mock.patch.object(sys, "argv", args), \
                 mock.patch("mfsflow.scripts.mapping_analysis.load_config", return_value=config), \
                 mock.patch("mfsflow.scripts.mapping_analysis.setup_gtf", return_value=("genes.gtf", "")), \
                 mock.patch("mfsflow.scripts.mapping_analysis.read_star_index_params", return_value={"sjdbOverhang": "100"}), \
                 mock.patch("mfsflow.scripts.mapping_analysis.determine_target_read_length") as read_length, \
                 redirect_stderr(stderr), self.assertRaises(SystemExit) as exc:
                mapping_main()
            self.assertEqual(exc.exception.code, 2)
            self.assertIn("error: Set STAR genome loading in one place", stderr.getvalue())
            self.assertNotIn("Traceback", stderr.getvalue())
            read_length.assert_not_called()

    def test_counting_parallel_option_parses_yaml_style_booleans(self):
        self.assertTrue(_config_bool("yes"))
        self.assertTrue(_config_bool(None, default=True))
        self.assertFalse(_config_bool("no", default=True))

    def test_parallel_fc_postprocessing_preserves_source_order_and_budget(self):
        created_processes = []

        class FakeProcess:
            def __init__(self, target, args, name):
                self.target = target
                self.args = args
                self.name = name
                self.exitcode = None
                self.pid = None
                created_processes.append(self)

            def start(self):
                self.pid = len(created_processes)
                source = self.args[6]
                with open(self.args[1], "wb") as handle:
                    handle.write(b"BAM")
                with open(self.args[2], "w", encoding="utf-8") as handle:
                    json.dump(
                        {
                            "read_stats": {source: {"Exon": 1}},
                            "coverage": [1] * 100,
                            "coverage_reads": 1,
                        },
                        handle,
                    )
                self.exitcode = 0

            def join(self):
                return None

            def is_alive(self):
                return False

            def terminate(self):
                self.exitcode = -15

        fake_context = SimpleNamespace(Process=FakeProcess)
        with tempfile.TemporaryDirectory() as tmpdir:
            internal = os.path.join(tmpdir, "internal.bam")
            umi = os.path.join(tmpdir, "umi.bam")
            for path in (internal, umi):
                with open(path, "wb") as handle:
                    handle.write(b"FC")

            with mock.patch(
                "mfsflow.scripts.run_featurecounts._parallel_postprocess_supported",
                return_value=True,
            ), mock.patch(
                "mfsflow.scripts.run_featurecounts.multiprocessing.get_context",
                return_value=fake_context,
            ):
                results = run_parallel_fc_postprocessing(
                    [("Internal", internal, 0), ("UMI", umi, 1)],
                    "samtools",
                    20,
                    {},
                    {},
                    True,
                    {},
                    {},
                    {"Internal": 0.5, "UMI": 0.25},
                    42,
                )

            self.assertEqual([result[0] for result in results], ["Internal", "UMI"])
            self.assertEqual([process.args[4] for process in created_processes], [4, 4])
            self.assertEqual(results[0][3]["Internal"]["Exon"], 1)
            self.assertFalse(os.path.exists(created_processes[0].args[2]))

    def test_parallel_fc_postprocessing_cleans_outputs_after_worker_failure(self):
        created_paths = []

        class FailingProcess:
            def __init__(self, target, args, name):
                self.args = args
                self.name = name
                self.exitcode = None
                self.pid = None

            def start(self):
                self.pid = 1
                for path in self.args[1:3]:
                    with open(path, "wb") as handle:
                        handle.write(b"partial")
                    created_paths.append(path)
                self.exitcode = 1 if self.name.endswith("umi") else 0

            def join(self):
                return None

            def is_alive(self):
                return False

            def terminate(self):
                self.exitcode = -15

        fake_context = SimpleNamespace(Process=FailingProcess)
        with tempfile.TemporaryDirectory() as tmpdir:
            internal = os.path.join(tmpdir, "internal.bam")
            umi = os.path.join(tmpdir, "umi.bam")
            for path in (internal, umi):
                with open(path, "wb") as handle:
                    handle.write(b"FC")

            with mock.patch(
                "mfsflow.scripts.run_featurecounts._parallel_postprocess_supported",
                return_value=True,
            ), mock.patch(
                "mfsflow.scripts.run_featurecounts.multiprocessing.get_context",
                return_value=fake_context,
            ):
                with self.assertRaisesRegex(RuntimeError, "UMI rc=1"):
                    run_parallel_fc_postprocessing(
                        [("Internal", internal, 0), ("UMI", umi, 1)],
                        "samtools",
                        8,
                        {},
                        {},
                        False,
                        {},
                        {},
                        {"Internal": 1.0, "UMI": 1.0},
                        42,
                    )

            self.assertTrue(created_paths)
            self.assertTrue(all(not os.path.exists(path) for path in created_paths))

    def test_build_star_misc_base_uses_target_specific_overhang(self):
        misc = build_star_misc_base(
            "/ref/star",
            8,
            "PE",
            False,
            "/tmp/genes.gtf",
            101,
            "samtools",
        )
        overhang_index = misc.index("--sjdbOverhang")
        self.assertEqual(misc[overhang_index + 1], "100")
        # stream_corrector outputs BAM; STAR must decode via samtools view
        command_index = misc.index("--readFilesCommand")
        self.assertEqual(misc[command_index + 1], "samtools view -@ 1")

    def test_pre_corrected_chunks_bypass_python_corrector(self):
        command, label = build_mapping_producer(
            ["chunk1.bam", "chunk2.bam"],
            False,
            "umi",
            "python3",
            "stream_corrector.py",
            "binning.tsv",
            "ids.tsv",
            "samtools",
        )
        self.assertEqual(command, ["samtools", "cat", "-o", "-", "chunk1.bam", "chunk2.bam"])
        self.assertEqual(label, "samtools cat")

    def test_raw_chunks_still_use_streaming_corrector(self):
        command, label = build_mapping_producer(
            ["chunk.raw.tagged.bam"],
            True,
            "internal",
            "python3",
            "stream_corrector.py",
            "binning.tsv",
            "ids.tsv",
            "samtools",
        )
        self.assertEqual(command[0:2], ["python3", "stream_corrector.py"])
        self.assertIn("internal", command)
        self.assertEqual(label, "stream_corrector")

    def test_build_star_misc_base_skips_overhang_when_index_has_sjdb(self):
        misc = build_star_misc_base(
            "/ref/star",
            8,
            "PE",
            True,
            "/tmp/genes.gtf",
            0,
            "samtools",
        )
        self.assertNotIn("--sjdbOverhang", misc)
        self.assertNotIn("--sjdbGTFfile", misc)

    def test_star_command_keeps_paths_with_spaces_as_single_arguments(self):
        command = build_star_command(
            "/tools with spaces/STAR",
            ["--genomeDir", "/reference with spaces/star"],
            "--clip3pAdapterSeq ACGT",
            True,
            "/output with spaces/sample.",
        )
        self.assertEqual(command[0], "/tools with spaces/STAR")
        self.assertEqual(command[2], "/reference with spaces/star")
        self.assertEqual(command[-1], "/output with spaces/sample.")
        self.assertIn("--twopassMode", command)

    def test_stream_corrector_failure_fails_mapping_even_when_star_succeeds(self):
        producer = mock.Mock(returncode=7)
        producer.stdout = mock.Mock()
        producer.poll.return_value = 7
        consumer = mock.Mock(returncode=0)
        consumer.poll.return_value = 0
        with mock.patch(
            "mfsflow.scripts.mapping_analysis.subprocess.Popen",
            side_effect=[producer, consumer],
        ) as popen, mock.patch("mfsflow.scripts.mapping_analysis.terminate_process_groups") as cleanup:
            with self.assertRaisesRegex(RuntimeError, "stream_corrector exited with code 7"):
                run_star_pipe(["python3", "stream_corrector.py"], ["STAR", "--readFilesIn", "/dev/stdin"])

        self.assertNotIn("shell", popen.call_args_list[1].kwargs)
        cleanup.assert_called_once_with([producer, consumer], grace=0.1)

    def test_mapping_timeout_kills_star_and_stream_corrector(self):
        producer = mock.Mock(returncode=None)
        producer.stdout = mock.Mock()
        producer.poll.return_value = None
        consumer = mock.Mock(returncode=None)
        consumer.poll.return_value = None
        with mock.patch(
            "mfsflow.scripts.mapping_analysis.subprocess.Popen",
            side_effect=[producer, consumer],
        ), mock.patch("mfsflow.scripts.mapping_analysis.terminate_process_groups") as cleanup:
            with self.assertRaisesRegex(RuntimeError, "timed out"):
                run_star_pipe(
                    ["python3", "stream_corrector.py"],
                    ["STAR", "--readFilesIn", "/dev/stdin"],
                    timeout=0.1,
                )

        cleanup.assert_called_once_with([producer, consumer], grace=0.1)

    def test_samtools_pipe_rejects_partial_output(self):
        from pathlib import Path
        with tempfile.TemporaryDirectory() as directory:
            tool = Path(directory, "samtools")
            tool.write_text("#!/bin/sh\nif [ \"$1\" = read ]; then echo record; exit \"$2\"; fi\n"
                            'cat > "$6"\nexit "${WRITER_RC:-0}"\n')
            tool.chmod(0o755)
            target = Path(directory, "result.bam")
            target.write_bytes(b"previous")
            for input_rc, output_rc in [(9, 0), (0, 8), (0, 0)]:
                def run():
                    with _samtools_postprocess_pipe([str(tool), "read", str(input_rc)], str(target), 1) as (src, dst):
                        for line in src:
                            dst.write(line)
                with mock.patch.dict(os.environ, WRITER_RC=str(output_rc)):
                    if input_rc or output_rc:
                        with self.assertRaises(subprocess.CalledProcessError) as error:
                            run()
                        self.assertEqual(error.exception.returncode, input_rc or output_rc)
                        self.assertEqual(target.read_bytes(), b"previous")
                    else:
                        run()
                        self.assertEqual(target.read_bytes(), b"record\n")
                self.assertEqual(set(os.listdir(directory)), {"result.bam", "samtools"})

    def test_mapping_resume_uses_filtering_manifest_after_tmp_root_change(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            outdir = os.path.join(tmpdir, "XPRESS_PROCESSING")
            old_tmp = os.path.join(tmpdir, "old-tmp")
            new_tmp = os.path.join(tmpdir, "new-tmp")
            os.makedirs(old_tmp)
            os.makedirs(new_tmp)
            for suffix in ("raw.tagged", "filtered.tagged.umi", "filtered.tagged.internal"):
                with open(os.path.join(new_tmp, f"sample.stale.{suffix}.bam"), "wb") as f:
                    f.write(b"stale")
            raw_bam = os.path.join(old_tmp, "sample.group_000.raw.tagged.bam")
            with open(raw_bam, "wb") as handle:
                handle.write(b"BAM")
            state_dir = stage_state_dir(outdir)
            os.makedirs(state_dir)
            with open(os.path.join(state_dir, "Filtering.manifest.json"), "w", encoding="utf-8") as handle:
                json.dump({"artifacts": [{"path": raw_bam}]}, handle)

            runtime = SimpleNamespace(
                project="sample",
                analysis_dir=outdir,
                tmp_merge_path=new_tmp,
                out_dir=outdir,
                python_exec="python3",
                yaml_file=os.path.join(outdir, "config", "run_config.yaml"),
                resolve_script=lambda name: name,
                which_stage="Mapping",
            )
            commands = []

            umi_chunks, int_chunks = run_mapping_stage(
                runtime,
                lambda command, _name: commands.append(command),
            )

            self.assertEqual(umi_chunks, [raw_bam])
            self.assertEqual(int_chunks, [raw_bam])
            self.assertIn(raw_bam, commands[0][commands[0].index("--umi_bam") + 1])

    def test_mapping_rerun_removes_stale_star_outputs_but_keeps_legacy_input(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            processing = os.path.join(tmpdir, "XPRESS_PROCESSING")
            os.makedirs(os.path.join(processing, "config"))
            stale = os.path.join(processing, "sample.filtered.tagged.internal.Aligned.out.bam")
            legacy = os.path.join(processing, "sample.filtered.tagged.internal.unmapped.bam")
            umi_chunk = os.path.join(tmpdir, "sample.raw.tagged.bam")
            for path in (stale, legacy, umi_chunk):
                with open(path, "wb") as handle:
                    handle.write(b"BAM")
            runtime = SimpleNamespace(
                project="sample",
                analysis_dir=processing,
                tmp_merge_path=os.path.join(processing, "intermediate", "tmp_merge"),
                out_dir=processing,
                python_exec="python3",
                yaml_file=os.path.join(processing, "config", "run_config.yaml"),
                resolve_script=lambda name: name,
                which_stage="Filtering",
            )

            run_mapping_stage(runtime, lambda _command, _name: None, umi_chunks=[umi_chunk])

            self.assertFalse(os.path.exists(stale))
            self.assertTrue(os.path.exists(legacy))

    def test_dge_reference_chunks_are_balanced_by_mapped_reads(self):
        chunks = balance_reference_chunks(
            ["chr1", "chr2", "chr3", "chr4"],
            {"chr1": 1000, "chr2": 600, "chr3": 400, "chr4": 1},
            2,
        )
        self.assertEqual(len(chunks), 2)
        loads = [sum({"chr1": 1000, "chr2": 600, "chr3": 400, "chr4": 1}[c] for c in chunk) for chunk in chunks]
        self.assertEqual(sorted(loads), [1000, 1001])

    def test_dge_cell_summary_preserves_existing_combined_stats_semantics(self):
        summary = summarize_exon_intron_counts(
            {"BC1": {"G1": 3, "G2": 2}},
            {"BC1": {"G1": 1, "G3": 4}},
        )
        self.assertEqual(summary["exon"]["BC1"], {"umis": 5, "genes": 2})
        self.assertEqual(summary["intron"]["BC1"], {"umis": 5, "genes": 2})
        self.assertEqual(summary["inex"]["BC1"], {"umis": 10, "genes": 3})

    def test_setup_gtf_decompresses_gzipped_gtf(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            gz_gtf = os.path.join(tmpdir, "genes.gtf.gz")
            with gzip.open(gz_gtf, "wt") as handle:
                handle.write('chr1\tT\texon\t1\t10\t.\t+\t.\tgene_id "g1";\n')

            final_gtf, extra = setup_gtf(
                {"reference": {"GTF_file": gz_gtf, "STAR_index": tmpdir}},
                "Sample01",
                tmpdir,
                "samtools",
            )

            self.assertEqual(extra, "")
            self.assertTrue(final_gtf.endswith("Sample01.final_annot.gtf"))
            with open(final_gtf) as handle:
                self.assertIn('gene_id "g1"', handle.read())

    def test_featurecounts_pe_layout_enables_pair_options(self):
        cmd = build_featurecounts_cmd(
            "featureCounts",
            "in.bam",
            "features.saf",
            "out.txt",
            4,
            1,
            "PE",
        )
        self.assertIn("-p", cmd)
        self.assertIn("--countReadPairs", cmd)
        self.assertIn("-C", cmd)

    def test_featurecounts_se_layout_does_not_enable_pair_options(self):
        cmd = build_featurecounts_cmd(
            "featureCounts",
            "in.bam",
            "features.saf",
            "out.txt",
            4,
            1,
            "SE",
        )
        self.assertNotIn("-p", cmd)
        self.assertNotIn("--countReadPairs", cmd)
        self.assertNotIn("-C", cmd)

    def test_resolve_counting_strand_modes_preserves_historical_internal_default(self):
        umi_mode, internal_mode = resolve_counting_strand_modes({"strand": 2})
        self.assertEqual((umi_mode, internal_mode), (2, 0))

    def test_resolve_counting_strand_modes_supports_explicit_internal_override(self):
        umi_mode, internal_mode = resolve_counting_strand_modes({"strand": 1, "internal_strand": 0})
        self.assertEqual((umi_mode, internal_mode), (1, 0))

    def test_should_count_read_filters_secondary_and_supplementary(self):
        self.assertTrue(should_count_read("q1\t99\tchr1\t1\t255\t50M\t=\t1\t0\tACGT\tFFFF"))
        self.assertFalse(should_count_read("q2\t355\tchr1\t1\t255\t50M\t=\t1\t0\tACGT\tFFFF"))
        self.assertFalse(should_count_read("q3\t2147\tchr1\t1\t255\t50M\t=\t1\t0\tACGT\tFFFF"))

    def test_pair_representative_counts_r1_once(self):
        r1 = "q1\t99\tchr1\t1\t255\t50M\t=\t1\t0\tACGT\tFFFF"
        r2 = "q1\t147\tchr1\t1\t255\t50M\t=\t1\t0\tACGT\tFFFF"
        self.assertTrue(is_pair_representative(r1))
        self.assertFalse(is_pair_representative(r2))

    def test_pair_representative_keeps_unmapped_r1_like_zumis(self):
        r1 = "q1\t69\t*\t0\t0\t*\t=\t1\t0\tACGT\tFFFF"
        r2 = "q1\t137\tchr1\t1\t255\t50M\t=\t0\t0\tACGT\tFFFF"
        self.assertTrue(is_pair_representative(r1))
        self.assertFalse(is_pair_representative(r2))

    def test_pair_representative_rejects_secondary_and_supplementary(self):
        secondary_r1 = "q1\t355\tchr1\t1\t255\t50M\t=\t1\t0\tACGT\tFFFF"
        supplementary_r1 = "q1\t2147\tchr1\t1\t255\t50M\t=\t1\t0\tACGT\tFFFF"
        self.assertFalse(is_pair_representative(secondary_r1))
        self.assertFalse(is_pair_representative(supplementary_r1))

    def test_single_end_record_is_always_representative(self):
        self.assertTrue(is_pair_representative("q1\t0\tchr1\t1\t255\t50M\t*\t0\t0\tACGT\tFFFF"))

    def test_normalize_read_category_collapses_unassigned_reasons(self):
        self.assertEqual(normalize_read_category("Exon"), "Exon")
        self.assertEqual(normalize_read_category("MappingQuality"), "Other_Unassigned")
        self.assertEqual(normalize_read_category("FragmentLength"), "Other_Unassigned")

    def test_sam_fallback_counts_missing_cb_as_unused(self):
        stats = collections.defaultdict(lambda: collections.defaultdict(int))
        line = "q1\t64\tchr1\t1\t255\t50M\t*\t0\t0\tACGT\tFFFF"
        update_read_stats(stats, line, "Exon", "UMI")
        self.assertEqual(1, stats["__NO_CB__"]["Unused BC"])

    def test_load_prefiltered_unused_bc_reads(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            stats_path = os.path.join(tmpdir, "stats", "sample.unused_bc_stats.json")
            os.makedirs(os.path.dirname(stats_path))
            with open(stats_path, "w", encoding="utf-8") as handle:
                json.dump({"unused_bc_reads": 12345}, handle)
            self.assertEqual(_load_prefiltered_unused_bc_reads(tmpdir, "sample"), 12345)
            self.assertEqual(_load_prefiltered_unused_bc_reads(tmpdir, "other"), 0)

    def test_build_mapping_producer_supports_drop_unassigned_flags(self):
        command, label = build_mapping_producer(
            ["chunk.raw.tagged.bam"],
            True,
            "umi",
            "python3",
            "stream_corrector.py",
            "binning.tsv",
            "ids.tsv",
            "samtools",
            drop_unassigned=True,
            unused_stats_out="/tmp/unused.json",
        )
        self.assertEqual(label, "stream_corrector")
        self.assertIn("--drop-unassigned", command)
        self.assertIn("--unused-stats-out", command)
        self.assertIn("/tmp/unused.json", command)

    def test_partition_contiguous_references_preserves_order(self):
        refs = ["chr1", "chr2", "chr3", "chr4", "chr5"]
        counts = {"chr1": 500, "chr2": 500, "chr3": 100, "chr4": 100, "chr5": 100}
        slices = partition_contiguous_references(refs, counts, 3)
        self.assertEqual([c for s in slices for c in s], refs)
        self.assertEqual(len(slices), 3)

    def test_index_bam_uses_multithreaded_samtools_when_available(self):
        with mock.patch(
            "mfsflow.scripts.dge_analysis._samtools_available",
            return_value=True,
        ), mock.patch(
            "mfsflow.scripts.dge_analysis.subprocess.check_call",
        ) as check_call:
            _index_bam("test.bam", "samtools", 16)
            check_call.assert_called_once_with(["samtools", "index", "-@", "16", "test.bam"])

    def test_prepare_indexed_bam_uses_level1_and_tmp_root(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            bam_path = os.path.join(tmpdir, "in.bam")
            tmp_root = os.path.join(tmpdir, "fast_tmp")
            with open(bam_path, "wb") as handle:
                handle.write(b"BAM")
            with mock.patch(
                "mfsflow.scripts.dge_analysis._bam_sort_order",
                return_value="unsorted",
            ), mock.patch(
                "mfsflow.scripts.dge_analysis.subprocess.check_call",
            ) as check_call, mock.patch(
                "mfsflow.scripts.dge_analysis._index_bam",
            ) as index_bam:
                sorted_bam, temp_path = _prepare_indexed_bam(
                    bam_path, "samtools", 8, tmp_root=tmp_root
                )
            self.assertEqual(sorted_bam, bam_path + ".temp_sorted.bam")
            self.assertEqual(temp_path, sorted_bam)
            sort_cmd = check_call.call_args.args[0]
            self.assertIn("-l", sort_cmd)
            self.assertEqual(sort_cmd[sort_cmd.index("-l") + 1], "1")
            t_arg = sort_cmd[sort_cmd.index("-T") + 1]
            self.assertTrue(t_arg.startswith(tmp_root))
            index_bam.assert_called_once_with(sorted_bam, "samtools", 8)

    def test_write_corrected_bam_parallel_falls_back_when_single_thread(self):
        with mock.patch(
            "mfsflow.scripts.dge_analysis.write_corrected_bam_single_pass",
        ) as single_pass:
            write_corrected_bam_parallel(
                "in.bam", "out.bam", {}, 1, 1, "samtools"
            )
            single_pass.assert_called_once_with("in.bam", "out.bam", {}, 1, 1)

    def test_write_corrected_bam_parallel_invokes_samtools_cat_without_threads_flag(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            in_bam = os.path.join(tmpdir, "in.bam")
            out_bam = os.path.join(tmpdir, "out.bam")
            with open(in_bam, "wb") as handle:
                handle.write(b"BAM")
            with open(in_bam + ".bai", "wb") as handle:
                handle.write(b"BAI")

            fake_bam = mock.MagicMock()
            fake_bam.__enter__.return_value = fake_bam
            fake_bam.references = ["chr1", "chr2"]
            fake_bam.get_index_statistics.return_value = [
                SimpleNamespace(contig="chr1", mapped=10),
                SimpleNamespace(contig="chr2", mapped=10),
            ]
            fake_pysam = SimpleNamespace(AlignmentFile=mock.Mock(return_value=fake_bam))
            fake_pool = mock.MagicMock()
            fake_pool.__enter__.return_value = fake_pool
            fake_ctx = SimpleNamespace(Pool=mock.Mock(return_value=fake_pool))

            def fake_check_call(cmd):
                out_idx = cmd.index("-o") + 1
                with open(cmd[out_idx], "wb") as handle:
                    handle.write(b"CAT")

            with mock.patch.dict("sys.modules", {"pysam": fake_pysam}), \
                 mock.patch("mfsflow.scripts.dge_analysis.pysam", fake_pysam, create=True), \
                 mock.patch("mfsflow.scripts.dge_analysis._samtools_available", return_value=True), \
                 mock.patch("mfsflow.scripts.dge_analysis.multiprocessing.get_all_start_methods", return_value=["fork"]), \
                 mock.patch("mfsflow.scripts.dge_analysis.multiprocessing.get_context", return_value=fake_ctx), \
                 mock.patch("mfsflow.scripts.dge_analysis.subprocess.check_call", side_effect=fake_check_call) as check_call:
                write_corrected_bam_parallel(
                    in_bam, out_bam, {}, 1, 4, "samtools", tmp_root=tmpdir
                )

            cat_cmd = check_call.call_args.args[0]
            self.assertEqual(cat_cmd[:3], ["samtools", "cat", "-o"])
            self.assertNotIn("-@", cat_cmd)

    def test_determine_target_read_length_forwards_drop_unassigned(self):
        from mfsflow.scripts.mapping_analysis import determine_target_read_length

        with mock.patch(
            "mfsflow.scripts.mapping_analysis.get_stream_corrected_read_length",
            return_value=90,
        ) as get_len:
            result = determine_target_read_length(
                ["raw.bam"],
                "umi",
                True,
                "binning.txt",
                "ids.tsv",
                "samtools",
                drop_unassigned=True,
            )
            self.assertEqual(result, 90)
            get_len.assert_called_once_with(
                ["raw.bam"],
                "binning.txt",
                "ids.tsv",
                "umi",
                drop_unassigned=True,
            )

    def test_samtools_cat_invocations_do_not_pass_threads_flag(self):
        import inspect
        import mfsflow.scripts.run_featurecounts as rf
        import mfsflow.scripts.dge_analysis as da

        for module in (rf, da):
            src = inspect.getsource(module)
            for line in src.splitlines():
                if "'cat'" in line or '"cat"' in line:
                    self.assertNotIn("-@", line, msg=f"Found unsupported -@ with samtools cat: {line}")

    def test_resolve_mfs_accel_prefers_explicit_executable(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            accel = os.path.join(tmpdir, "mfs-accel")
            with open(accel, "wb") as handle:
                handle.write(b"#!/bin/sh\n")
            os.chmod(accel, 0o755)
            self.assertEqual(_resolve_mfs_accel({"mfs_accel_exec": accel}), accel)

    def test_run_rust_fc_postprocessing_collects_outputs_in_order(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            internal = os.path.join(tmpdir, "internal.bam")
            umi = os.path.join(tmpdir, "umi.bam")
            gtf = os.path.join(tmpdir, "genes.gtf")
            saf = os.path.join(tmpdir, "introns.saf")
            for path in (internal, umi, gtf, saf):
                with open(path, "wb") as handle:
                    handle.write(b"DATA")

            launched = []

            class FakeProc:
                def __init__(self, cmd):
                    launched.append(cmd)
                    self.returncode = 0
                    out_bam = cmd[cmd.index("--output") + 1]
                    stats_json = cmd[cmd.index("--stats-out") + 1]
                    source = cmd[cmd.index("--source-label") + 1]
                    with open(out_bam, "wb") as handle:
                        handle.write(b"OUTBAM")
                    with open(stats_json, "w", encoding="utf-8") as handle:
                        json.dump(
                            {
                                "read_stats": {source: {"Exon": 2}},
                                "coverage": [1.0] * 100,
                                "coverage_reads": 2,
                            },
                            handle,
                        )

                def poll(self):
                    return self.returncode

                def wait(self):
                    return self.returncode

            with mock.patch("mfsflow.scripts.run_featurecounts.subprocess.Popen", side_effect=FakeProc):
                results = run_rust_fc_postprocessing(
                    "/usr/local/bin/mfs-accel",
                    [("Internal", internal, 0), ("UMI", umi, 1)],
                    16,
                    gtf,
                    saf,
                    True,
                    {"Internal": 0.5, "UMI": 0.25},
                    42,
                )

            self.assertEqual([r[0] for r in results], ["Internal", "UMI"])
            self.assertEqual(results[0][3]["Internal"]["Exon"], 2)
            self.assertEqual(results[1][3]["UMI"]["Exon"], 2)
            self.assertIn("--collect-coverage", launched[0])
            self.assertEqual(launched[0][launched[0].index("--threads") + 1], "8")
            for r in results:
                if os.path.exists(r[2]):
                    os.remove(r[2])

    def test_effective_intron_is_reverse_flips_paired_r2_for_stranded_intron(self):
        r1 = SimpleNamespace(is_paired=True, is_read2=False, is_reverse=False)
        r2 = SimpleNamespace(is_paired=True, is_read2=True, is_reverse=True)
        intron_index = {("chr1", "+", 0): [(100, 300, "G1")]}
        intron_starts = {("chr1", "+", 0): [100]}

        self.assertEqual(
            _best_intron_assignment(
                "chr1", [(120, 140)], 1, _effective_intron_is_reverse(r1), intron_index, intron_starts
            ),
            ("G1", "Intron"),
        )
        self.assertEqual(
            _best_intron_assignment(
                "chr1", [(180, 200)], 1, _effective_intron_is_reverse(r2), intron_index, intron_starts
            ),
            ("G1", "Intron"),
        )

    def test_hybrid_intron_pairs_preserve_order_and_resolve_combined_overlap(self):
        def sam(name, flag, pos):
            return f"{name}\t{flag}\tchr1\t{pos}\t60\t20M\t=\t0\t0\t*\t*\tXS:Z:Unassigned_NoFeatures\n"

        # Interleaved pairs force the lookup for separated mates. The tie
        # and the reverse-order pair take the adjacent fast path.
        rows = [sam("r2", 99, 10), sam("r1", 99, 105), sam("r2", 147, 105),
                sam("r1", 147, 10), sam("tie", 99, 105), sam("tie", 147, 205),
                sam("winner", 147, 218), sam("winner", 99, 105)]
        index = {("chr1", "+", 0): [(100, 150, "A"), (200, 225, "B")]}
        results = list(_fragment_introns(rows, lambda: iter(rows), 1, index, {}))
        self.assertEqual([row for row, call in results], rows)
        self.assertEqual([call for row, call in results],
                         [("A", "Intron")] * 4 + [(None, "Ambiguity")] * 2 + [("A", "Intron")] * 2)

    def test_rust_serial_postprocess_stops_after_first_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            outputs = [(label, os.path.join(directory, label), 1) for label in ("Internal", "UMI")]
            def start(cmd):
                for opt in ("--output", "--stats-out"):
                    with open(cmd[cmd.index(opt) + 1], "w") as handle:
                        handle.write("partial")
                return mock.Mock(wait=mock.Mock(return_value=7), poll=mock.Mock(return_value=7))
            with mock.patch("mfsflow.scripts.run_featurecounts.subprocess.Popen", side_effect=start) as launch:
                with self.assertRaisesRegex(RuntimeError, "Internal rc=7"):
                    run_rust_fc_postprocessing("accel", outputs, 4, None, None, False,
                                               {"Internal": 0, "UMI": 0}, 42, parallel=False)
            launch.assert_called_once()
            self.assertEqual(os.listdir(directory), [])

    def test_run_rust_fc_postprocessing_respects_parallel_false_and_single_thread(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            internal = os.path.join(tmpdir, "internal.bam")
            umi = os.path.join(tmpdir, "umi.bam")
            for path in (internal, umi):
                with open(path, "wb") as handle:
                    handle.write(b"DATA")

            active_counts = []
            current_active = [0]
            launched = []

            class FakeSeqProc:
                def __init__(self, cmd):
                    current_active[0] += 1
                    active_counts.append(current_active[0])
                    launched.append(cmd)
                    self.returncode = 0
                    out_bam = cmd[cmd.index("--output") + 1]
                    stats_json = cmd[cmd.index("--stats-out") + 1]
                    source = cmd[cmd.index("--source-label") + 1]
                    with open(out_bam, "wb") as handle:
                        handle.write(b"OUTBAM")
                    with open(stats_json, "w", encoding="utf-8") as handle:
                        json.dump({"read_stats": {source: {"Exon": 1}}, "coverage": [0.0] * 100, "coverage_reads": 0}, handle)

                def poll(self):
                    return self.returncode

                def wait(self):
                    current_active[0] -= 1
                    return self.returncode

            with mock.patch("mfsflow.scripts.run_featurecounts.subprocess.Popen", side_effect=FakeSeqProc):
                results = run_rust_fc_postprocessing(
                    "/usr/local/bin/mfs-accel",
                    [("Internal", internal, 0), ("UMI", umi, 1)],
                    4,
                    None,
                    None,
                    False,
                    {"Internal": 0.0, "UMI": 0.0},
                    42,
                    parallel=False,
                )
            self.assertEqual(active_counts, [1, 1])
            self.assertEqual(launched[0][launched[0].index("--threads") + 1], "4")
            for r in results:
                if os.path.exists(r[2]):
                    os.remove(r[2])

            active_counts.clear()
            launched.clear()
            with mock.patch("mfsflow.scripts.run_featurecounts.subprocess.Popen", side_effect=FakeSeqProc):
                results = run_rust_fc_postprocessing(
                    "/usr/local/bin/mfs-accel",
                    [("Internal", internal, 0), ("UMI", umi, 1)],
                    1,
                    None,
                    None,
                    False,
                    {"Internal": 0.0, "UMI": 0.0},
                    42,
                    parallel=True,
                )
            self.assertEqual(active_counts, [1, 1])
            self.assertEqual(launched[0][launched[0].index("--threads") + 1], "1")
            for r in results:
                if os.path.exists(r[2]):
                    os.remove(r[2])

    def test_counting_stage_dispatches_fused_or_fallback(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = SimpleNamespace(
                project="proj",
                analysis_dir=tmpdir,
                yaml_file=os.path.join(tmpdir, "run_config.yaml"),
                python_exec="python3",
                tools=SimpleNamespace(samtools="samtools"),
                resolve_script=lambda name: name,
                config={
                    "make_stats": True,
                    "counting_opts": {"featurecounts_strategy": "hybrid"},
                    "performance_opts": {"fused_counting_dge": True},
                },
            )
            for options, capability, expected in (
                ({
                    "make_sorted_bam": True,
                    "num_threads": 8,
                    "performance_opts": {"max_dge_workers": 4, "bam_sort_threads": 6, "bam_sort_memory_mb": 32},
                }, True, "fused"),
                ({}, True, "fused"),
                ({"counting_opts": {"featurecounts_strategy": "two_pass"}}, True, "matrix"),
                ({"performance_opts": {"fused_counting_dge": False}}, True, "legacy"),
                ({"performance_opts": {"use_rust_dge": False}, "make_sorted_bam": True}, True, "legacy"),
                ({"make_ub_bam": True}, False, "legacy"),
                ({}, False, "matrix"),
            ):
                with self.subTest(options=options, capability=capability):
                    runtime.config = {"make_stats": True, **options}
                    calls = []
                    probe = SimpleNamespace(
                        stdout="reference_dictionary_validation" if capability else "",
                        returncode=0,
                    )
                    with mock.patch("mfsflow.stages.counting.resolve_mfs_accel", return_value="/mfs-accel"), mock.patch(
                        "mfsflow.stages.counting.subprocess.run", return_value=probe
                    ):
                        execution = run_counting_stage(runtime, lambda cmd, _label: calls.append(cmd))
                    if expected == "fused":
                        self.assertEqual(execution["backend"], "rust_count_dge")
                        if options.get("make_sorted_bam"):
                            self.assertEqual(execution["counting_threads"], 4)
                            self.assertEqual(execution["bam_sort"], {"threads": 4, "memory_mb_per_thread": 32})
                        else:
                            self.assertNotIn("bam_sort", execution)
                        self.assertEqual(len(calls), 1)
                        self.assertEqual(calls[0][1], "run_fused_count_dge.py")
                        self.assertEqual(calls[0][-2:], ["--accelerator", "/mfs-accel"])
                    else:
                        self.assertEqual(
                            execution["backend"], "featurecounts_dge" if expected == "legacy" else "featurecounts_matrix_only"
                        )
                        self.assertEqual(calls[0][1], "run_featurecounts.py")
                        self.assertEqual("--matrix-only" in calls[0], expected == "matrix")
                        if expected == "legacy":
                            self.assertEqual(calls[1][1], "dge_analysis.py")
                        else:
                            self.assertEqual(len(calls), 1)

    def test_build_fused_count_dge_spec_populates_inputs_and_out_bam(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            umi_bam = os.path.join(tmpdir, "umi.Aligned.out.bam")
            gtf = os.path.join(tmpdir, "proj.final_annot.gtf")
            cfg_dir = os.path.join(tmpdir, "config")
            os.makedirs(cfg_dir, exist_ok=True)
            with open(umi_bam, "wb") as h:
                h.write(b"BAM")
            with open(gtf, "w", encoding="utf-8") as h:
                h.write('chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "GeneOne";\n')
            with open(os.path.join(cfg_dir, "expect_id_barcode.tsv"), "w", encoding="utf-8") as h:
                h.write("wellID\tumi_barcodes\tinternal_barcodes\nA1\tAAAA\tCCCC\n")

            cfg = {
                "make_stats": False,
                "make_sorted_bam": True,
                "read_layout": "PE",
                "counting_opts": {"introns": "no", "multi_overlap": "false", "Ham_Dist": 0},
                "barcodes": {"umi_hamming_distance": 1},
                "performance_opts": {},
            }
            with mock.patch(
                "mfsflow.scripts.run_fused_count_dge.get_bam_chromosomes",
                return_value={"chr1"},
            ):
                spec = build_fused_count_dge_spec(
                    cfg, umi_bam, None, tmpdir, "proj", "samtools", 8
                )
            self.assertEqual(len(spec["inputs"]), 1)
            self.assertEqual(spec["inputs"][0]["source_label"], "UMI")
            self.assertFalse(spec["count_introns"])
            self.assertFalse(spec["allow_multi_overlap"])
            self.assertTrue(spec["sort_out_bam"])
            self.assertTrue(spec["out_bam"].endswith("proj.filtered.Aligned.GeneTagged.UBcorrected.sorted.bam"))
            self.assertEqual(spec["barcodes"], ["A1"])
            self.assertEqual(spec["ham_dist"], 0)
            self.assertEqual(spec["genes"], [["G1", "GeneOne"]])
            self.assertIsNone(spec["bam_sort_threads"])
            self.assertIsNone(spec["bam_sort_memory_mb"])

            cfg["performance_opts"].update(bam_sort_threads=2, bam_sort_memory_mb="128")
            cfg["make_stats"] = True
            cfg["counting_opts"]["gene_body_max_reads"] = 25
            with mock.patch(
                "mfsflow.scripts.run_fused_count_dge.get_bam_chromosomes", return_value={"chr1"}
            ), mock.patch(
                "mfsflow.scripts.run_fused_count_dge.primary_mapped_for_coverage", return_value=100
            ) as scan:
                deferred = build_fused_count_dge_spec(
                    cfg, umi_bam, None, tmpdir, "proj", "samtools", 8
                )
                scan.assert_not_called()
                self.assertTrue(deferred["defer_coverage_sampling"])
                self.assertEqual(deferred["bam_sort_threads"], 2)
                self.assertEqual(deferred["bam_sort_memory_mb"], 128)

                for legacy_binary in (False, True):
                    cfg["make_sorted_bam"] = legacy_binary
                    direct = build_fused_count_dge_spec(
                        cfg, umi_bam, None, tmpdir, "proj", "samtools", 8,
                        defer_coverage_supported=not legacy_binary,
                    )
                    self.assertFalse(direct["defer_coverage_sampling"])
                    self.assertEqual(direct["inputs"][0]["coverage_sample_fraction"], 0.25)
                self.assertEqual(scan.call_count, 2)
                cfg["performance_opts"]["bam_sort_memory_mb"] = 0
                with self.assertRaisesRegex(ValueError, "bam_sort_memory_mb"):
                    build_fused_count_dge_spec(
                        cfg, umi_bam, None, tmpdir, "proj", "samtools", 8
                    )

    def test_choose_assignment_from_xt_and_gtf_attr_boundaries(self):
        from mfsflow.scripts.run_featurecounts import (
            _choose_assignment_from_xt,
            _parse_gene_id,
            _parse_gene_name,
        )

        self.assertEqual(_choose_assignment_from_xt(["G1,G2"]), ("G1", "E", "Exon"))
        self.assertEqual(
            _choose_assignment_from_xt(["G1__INTRON__1,G2__INTRON__2"]),
            ("G1", "N", "Intron"),
        )
        self.assertEqual(
            _choose_assignment_from_xt(["G1__INTRON__1,G2"]),
            ("G2", "E", "Exon"),
        )

        attrs = 'ref_gene_id "WRONG_ID"; gene_id "REAL_ID"; ref_gene_name "WRONG_NAME"; gene_name_source "havana";'
        self.assertEqual(_parse_gene_id(attrs), "REAL_ID")
        self.assertEqual(_parse_gene_name(attrs, "REAL_ID"), "REAL_ID")
        self.assertEqual(
            _parse_gene_name('gene_id "G2"; ref_gene_name "WRONG2"; gene_name "REAL_NAME";', "G2"),
            "REAL_NAME",
        )


if __name__ == "__main__":
    unittest.main()
