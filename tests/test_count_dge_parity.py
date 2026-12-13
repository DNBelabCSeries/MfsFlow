"""Run both Counting paths against the same STAR-like BAMs in Linux CI."""

import gzip
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

import mfsflow
from mfsflow.stages.counting import run_counting_stage


SCRIPT_DIR = Path(mfsflow.__file__).resolve().parent / "scripts"
ACCEL = os.environ.get("MFSFLOW_PARITY_ACCEL")
FEATURECOUNTS = os.environ.get("MFSFLOW_PARITY_FEATURECOUNTS")
SAMTOOLS = os.environ.get("MFSFLOW_PARITY_SAMTOOLS")
FINAL_BAM = "sample.filtered.Aligned.GeneTagged.UBcorrected.sorted.bam"


@unittest.skipUnless(ACCEL and FEATURECOUNTS and SAMTOOLS, "requires the three CI parity executables")
class CountDgeParityTests(unittest.TestCase):
    def inputs(self, directory, swapped=False, supplementary=False, multi_overlap=False, repeats=1, r2_only=False):
        import pysam

        (directory / "config").mkdir(parents=True)
        (directory / "config/expect_id_barcode.tsv").write_text("wellID\tUMI\tInternal\nA1\tAAAA\tCCCC\n")
        exons = [(1, 100, "G1"), (250, 360, "G1"), (500, 610, "G2")]
        if multi_overlap:
            exons.extend([(1000, 1150, "G4"), (1005, 1150, "G3")])
        with (directory / "sample.final_annot.gtf").open("w") as gtf:
            for start, stop, gene in exons:
                gtf.write(f'chr1\tfixture\texon\t{start}\t{stop}\t.\t+\t.\tgene_id "{gene}"; transcript_id "{gene}";\n')

        branches = {
            "umi": [
                ("exon1", 10, 30, "ACGT"),
                ("exon2", 10, 30, "ACGA"),
                ("r2_intron", 380, 120, "TTTT"),
                ("both_intron", 120, 140, "TTTA"),
                ("outside", 800, 850, "GGGG"),
            ],
            "internal": [
                ("internal_exon", 520, 550, None),
                ("internal_shared_gene", 20, 50, None),
            ],
        }
        if multi_overlap:
            branches["umi"].append(("multi_overlap", 1020, 1080, "AGTC"))
        for branch, pairs in branches.items():
            chroms = ["chr2", "chr1"] if swapped and branch == "umi" else ["chr1", "chr2"]
            header = {"HD": {"SO": "unsorted", "VN": "1.6"}, "SQ": [{"SN": c, "LN": 2000} for c in chroms]}
            bam_path = directory / f"sample.filtered.tagged.{branch}.Aligned.out.bam"
            with pysam.AlignmentFile(bam_path, "wb", header=header) as bam:
                for idx in range(repeats * len(pairs)):
                    name, first, second, umi = pairs[idx % len(pairs)]
                    alignments = [(99, first, second), (147, second, first)]
                    if supplementary and name == "exon1":
                        alignments.append((99 | 2048, first + 1, second))
                    for flag, pos, mate in alignments:
                        record = pysam.AlignedSegment()
                        record.query_name = name if repeats == 1 else f"{name}_{idx}"
                        record.flag = flag
                        record.reference_id = record.next_reference_id = chroms.index("chr1")
                        record.reference_start, record.next_reference_start = pos, mate
                        record.query_sequence = "A" * 20
                        record.cigarstring = "20M"
                        record.mapping_quality = 60
                        record.set_tag("CB", "A1")
                        record.set_tag("NH", 1)
                        if umi:
                            record.set_tag("UR", umi)
                        bam.write(record)
                if r2_only and branch == "umi":
                    chr1_idx = chroms.index("chr1")
                    for name, pos, ur, unplaced in [
                        ("r2_only_exon", 30, "CCGG", False),
                        ("r2_only_intron", 130, "GGCC", False),
                        ("unplaced_r2_exon", 30, "AACC", True),
                        ("unplaced_r2_intron", 130, "CGTA", True),
                    ]:
                        r1 = pysam.AlignedSegment()
                        r1.query_name = name
                        r1.flag = 101
                        r1.reference_id = -1 if unplaced else chr1_idx
                        r1.reference_start = -1 if unplaced else pos
                        r1.next_reference_id = chr1_idx
                        r1.next_reference_start = pos
                        r1.query_sequence = "A" * 20
                        r1.mapping_quality = 0
                        r1.set_tag("CB", "A1")
                        r1.set_tag("UR", ur)
                        bam.write(r1)

                        r2 = pysam.AlignedSegment()
                        r2.query_name = name
                        r2.flag = 153
                        r2.reference_id = chr1_idx
                        r2.reference_start = pos
                        r2.next_reference_id = -1 if unplaced else chr1_idx
                        r2.next_reference_start = -1 if unplaced else pos
                        r2.query_sequence = "A" * 20
                        r2.cigarstring = "20M"
                        r2.mapping_quality = 60
                        r2.set_tag("CB", "A1")
                        r2.set_tag("NH", 1)
                        r2.set_tag("UR", ur)
                        bam.write(r2)

                    for flag in (77, 141):
                        rec = pysam.AlignedSegment()
                        rec.query_name = "both_unmapped"
                        rec.flag = flag
                        rec.reference_id = rec.next_reference_id = -1
                        rec.reference_start = rec.next_reference_start = -1
                        rec.query_sequence = "A" * 20
                        rec.mapping_quality = 0
                        rec.set_tag("CB", "A1")
                        rec.set_tag("UR", "ATAT")
                        bam.write(rec)

    def count(
        self, directory, fusion, distance, swapped=False, supplementary=False,
        coverage_target=0, multi_overlap=False, samtools=SAMTOOLS, threads=2, repeats=1,
        job_memory_mib=None, r2_only=False, tmp_root=None,
    ):
        self.inputs(directory, swapped, supplementary, multi_overlap, repeats, r2_only=r2_only)
        profile_writeback = fusion and (distance == 1 or coverage_target > 0)
        config = {
            "project": "sample", "out_dir": str(directory), "read_layout": "PE",
            "make_sorted_bam": True, "make_stats": True, "make_h5ad": True,
            "mfs_accel_exec": ACCEL, "samtools_exec": samtools, "featureCounts_exec": FEATURECOUNTS,
            "num_threads": threads,
            "performance_opts": {} if fusion else {"fused_counting_dge": False},
            "counting_opts": {
                "Ham_Dist": distance, "gene_body_max_reads": coverage_target, "multi_overlap": multi_overlap,
            },
        }
        if fusion and distance == 1:
            config["performance_opts"].update(bam_sort_threads=1, bam_sort_memory_mb=2)
        if tmp_root:
            config["performance_opts"]["tmp_root"] = tmp_root
        yaml_file = directory / "config/run.yaml"
        yaml_file.write_text(json.dumps(config))
        env = os.environ.copy()
        if job_memory_mib is not None:
            env.update(SLURM_JOB_ID="42", SLURM_MEM_PER_NODE=str(job_memory_mib))
        if profile_writeback:
            env["MFSFLOW_PROFILE_BAM_WRITEBACK"] = "1"
        runtime = SimpleNamespace(
            project="sample", analysis_dir=str(directory), yaml_file=str(yaml_file),
            python_exec=sys.executable, tools=SimpleNamespace(samtools=samtools),
            resolve_script=lambda name: str(SCRIPT_DIR / name), config=config, exec_env=env,
        )
        commands = []

        def execute(command, _label):
            commands.append(Path(command[1]).name)
            result = subprocess.run(command, capture_output=True, text=True, env=env)
            if result.returncode:
                raise RuntimeError(result.stdout + result.stderr)
            if tmp_root == "/dev/shm":
                self.assertIn("using piped sort", result.stderr)
                self.assertNotIn("chromosome-bucketed mode", result.stderr)
            if fusion and distance == 1:
                self.assertIn("BAM sort: -@ 1, memory per sorting thread: 2 MiB", result.stderr)
            if job_memory_mib is not None and distance == 0:
                self.assertIn("BAM sort: -@ 0, memory per sorting thread: 48 MiB", result.stderr)
            if profile_writeback:
                self.assertIn("Pass 2 profile (UMI)", result.stderr)

        execution = run_counting_stage(runtime, execute)
        if job_memory_mib is not None and distance == 0:
            self.assertEqual(execution["bam_sort"], {
                "threads": 0, "memory_mb_per_thread": 48,
                "job_memory_limit_mib": 96, "memory_source": "Slurm --mem",
            })
        return commands

    def outputs(self, directory):
        files = {}
        for path in (directory / "expression").rglob("*.gz"):
            with gzip.open(path, "rt") as handle:
                files[path.relative_to(directory)] = [line for line in handle if not line.startswith("%")]
        for path in (directory / "stats").glob("*.json"):
            files[path.relative_to(directory)] = json.loads(path.read_text())
        return files

    def test_default_matches_featurecounts_outputs(self):
        import anndata
        import pysam

        for distance in (0, 1):
            with self.subTest(distance=distance), TemporaryDirectory() as tmpdir:
                legacy = Path(tmpdir) / "legacy"
                fused = Path(tmpdir) / "fused"
                self.assertEqual(self.count(legacy, False, distance), ["run_featurecounts.py", "dge_analysis.py"])
                self.assertEqual(self.count(fused, True, distance, job_memory_mib=96), ["run_fused_count_dge.py"])
                self.assertEqual(self.outputs(legacy), self.outputs(fused))
                self.assertFalse(list(fused.glob("*.temp_sorted.bam")))

                def records(directory):
                    with pysam.AlignmentFile(directory / FINAL_BAM) as bam:
                        self.assertTrue(bam.has_index())
                        return sorted(
                            (r.query_name, r.flag, r.reference_name, r.reference_start, r.cigarstring,
                             tuple(r.get_tag(tag) if r.has_tag(tag) else "" for tag in ("GX", "RE", "UB")))
                            for r in bam.fetch(until_eof=True)
                        )

                self.assertEqual(records(legacy), records(fused))
                left, right = [anndata.read_h5ad(directory / "expression/sample.h5ad") for directory in (legacy, fused)]
                self.assertTrue(left.obs_names.equals(right.obs_names) and left.var_names.equals(right.var_names))
                self.assertEqual((left.X != right.X).nnz, 0)
                self.assertEqual(left.layers.keys(), right.layers.keys())
                for name in left.layers:
                    self.assertEqual((left.layers[name] != right.layers[name]).nnz, 0)

    def test_parallel_counting_matches_single_thread_across_batch_boundaries(self):
        import pysam

        with TemporaryDirectory() as tmpdir:
            serial, parallel = (Path(tmpdir) / mode for mode in ("serial", "parallel"))
            self.count(serial, True, 0, coverage_target=160, threads=1, repeats=900)
            self.count(parallel, True, 0, coverage_target=160, threads=12, repeats=900)
            self.assertEqual(self.outputs(serial), self.outputs(parallel))

            def records(root):
                with pysam.AlignmentFile(root / FINAL_BAM) as bam:
                    return [record.to_string() for record in bam.fetch("chr1")]

            self.assertEqual(records(serial), records(parallel))

    def test_bucket_sort_matches_pipe_including_reverse_unplaced(self):
        import pysam
        from unittest.mock import patch

        initial = self.inputs

        def mixed(directory, *args, **kwargs):
            initial(directory, *args, **kwargs)
            path = next(directory.glob("*umi.Aligned.out.bam"))
            temp = path.with_suffix(".mixed.bam")
            with pysam.AlignmentFile(path) as source, pysam.AlignmentFile(temp, "wb", template=source) as out:
                for record in source:
                    out.write(record)
                for index, flag in enumerate((4, 20, 4, 20, 0)):
                    rec = pysam.AlignedSegment()
                    rec.query_name = f"extra{index}"
                    rec.query_sequence = "AAAA"
                    rec.flag = flag
                    if flag == 0:
                        rec.reference_id = 1
                        rec.reference_start = 2
                        rec.cigarstring = "4M"
                    out.write(rec)
            os.replace(temp, path)

        results = []
        with TemporaryDirectory() as tmp, patch.object(self, "inputs", mixed):
            for mode in ("0", "1", "tmpfs"):
                directory = Path(tmp) / mode
                with patch.dict(os.environ, MFSFLOW_BUCKET_SORT="1" if mode == "tmpfs" else mode):
                    self.count(directory, True, 1, threads=12, repeats=950,
                               tmp_root="/dev/shm" if mode == "tmpfs" else None)
                with pysam.AlignmentFile(directory / FINAL_BAM) as bam:
                    records = [r.to_string() for r in bam]
                    self.assertEqual(len(records), 13305)
                    self.assertEqual(len(list(bam.fetch("chr2"))), 1)
                results.append((self.outputs(directory), records))
        self.assertEqual(results[0], results[1])
        self.assertEqual(results[0], results[2])

    def test_sort_writes_bai_inline_or_uses_compatibility_fallback(self):
        import pysam

        for inline in (True, False):
            with self.subTest(inline=inline), TemporaryDirectory() as tmpdir:
                root = Path(tmpdir)
                log = root / "samtools.commands"
                wrapper = root / "samtools"
                simulated_help = (
                    "" if inline else
                    'if test "$1" = sort && test "$2" = --help; then exit 1; fi\n'
                )
                wrapper.write_text(
                    "#!/bin/sh\n" + simulated_help
                    + f'printf "%s\\n" "$*" >> {shlex.quote(str(log))}\n'
                    + f'exec {shlex.quote(SAMTOOLS)} "$@"\n'
                )
                wrapper.chmod(0o755)
                run_dir = root / "run"
                self.count(run_dir, True, 0, samtools=str(wrapper))
                with pysam.AlignmentFile(run_dir / FINAL_BAM) as bam:
                    self.assertTrue(bam.has_index())
                    self.assertIn("exon1", {record.query_name for record in bam.fetch("chr1", 0, 100)})
                self.assertTrue((run_dir / (FINAL_BAM + ".bai")).is_file())
                self.assertFalse((run_dir / (FINAL_BAM + ".csi")).exists())
                self.assertFalse(list(run_dir.glob(".*.tmp.bam*")))
                calls = log.read_text().splitlines()
                sort = next(call for call in calls if call.startswith("sort -@"))
                self.assertEqual("--write-index" in sort, inline)
                self.assertEqual(sum(call.startswith("index ") for call in calls), int(not inline))

    def test_multi_overlap_preserves_xt_and_counts_first_gene_in_both_paths(self):
        import pysam

        def tags(directory):
            with pysam.AlignmentFile(directory / FINAL_BAM) as bam:
                return [
                    tuple(record.get_tag(tag) for tag in ("XT", "XN", "GX", "RE", "UB"))
                    for record in bam.fetch(until_eof=True) if record.query_name == "multi_overlap"
                ]

        with TemporaryDirectory() as tmpdir:
            legacy = Path(tmpdir) / "legacy"
            fused = Path(tmpdir) / "fused"
            self.count(legacy, False, 0, multi_overlap=True)
            self.count(fused, True, 0, multi_overlap=True)
            self.assertEqual(self.outputs(legacy), self.outputs(fused))
            expected = [("G3,G4", 2, "G3", "E", "AGTC")] * 2
            self.assertEqual(tags(legacy), expected)
            self.assertEqual(tags(fused), expected)

    def test_rejects_differently_ordered_reference_dictionaries(self):
        with TemporaryDirectory() as tmpdir:
            directory = Path(tmpdir)
            with self.assertRaisesRegex(RuntimeError, "BAM reference dictionary mismatch"):
                self.count(directory, True, 1, swapped=True)
            self.assertFalse((directory / FINAL_BAM).exists())
            self.assertFalse(list((directory / "expression").glob("*.umi")))

    def test_supplementary_records_and_coverage_sampling(self):
        import pysam

        def supplementary_tags(directory):
            with pysam.AlignmentFile(directory / FINAL_BAM) as bam:
                records = [record for record in bam.fetch(until_eof=True) if record.is_supplementary]
                self.assertEqual([record.query_name for record in records], ["exon1"])
                return dict(records[0].get_tags())

        with TemporaryDirectory() as tmpdir:
            legacy = Path(tmpdir) / "legacy"
            fused = Path(tmpdir) / "fused"
            self.count(legacy, False, 0, supplementary=True, coverage_target=2)
            self.count(fused, True, 0, supplementary=True, coverage_target=2)

            legacy_outputs, fused_outputs = self.outputs(legacy), self.outputs(fused)
            stats_path = Path("stats/sample.read_stats.json")
            legacy_stats = legacy_outputs.pop(stats_path)
            fused_stats = fused_outputs.pop(stats_path)
            self.assertEqual(legacy_outputs, fused_outputs)
            self.assertEqual(legacy_stats["read_stats"], fused_stats["read_stats"])
            self.assertAlmostEqual(legacy_stats["coverage_umi_sample_fraction"], 2 / 6)
            self.assertAlmostEqual(fused_stats["coverage_umi_sample_fraction"], 2 / 5)

            self.assertEqual(supplementary_tags(legacy)["GX"], "G1")
            fused_tags = supplementary_tags(fused)
            self.assertEqual(fused_tags["UR"], "ACGT")
            self.assertNotIn("GX", fused_tags)
            self.assertNotIn("RE", fused_tags)

    def test_r2_only_mapped_exon_and_intron_parity(self):
        import pysam

        for distance in (0, 1):
            with self.subTest(distance=distance), TemporaryDirectory() as tmpdir:
                legacy = Path(tmpdir) / "legacy"
                fused = Path(tmpdir) / "fused"
                self.count(legacy, False, distance, r2_only=True)
                self.count(fused, True, distance, r2_only=True)

                legacy_outputs = self.outputs(legacy)
                fused_outputs = self.outputs(fused)
                self.assertEqual(legacy_outputs, fused_outputs)

                stats = fused_outputs[Path("stats/sample.read_stats.json")]["read_stats"]["A1"]
                self.assertEqual(stats["Exon"], 6)
                self.assertEqual(stats["Intron"], 4)
                self.assertEqual(stats["Unmapped"], 1)

                cms = fused_outputs[Path("stats/sample.cell_matrix_stats.json")]
                self.assertEqual(cms["read"]["exon"]["A1"]["umis"], 6)
                self.assertEqual(cms["read"]["intron"]["A1"]["umis"], 4)
                self.assertEqual(cms["read"]["inex"]["A1"]["umis"], 10)
                expected_umi_exon = 4 if distance == 0 else 3
                expected_umi_intron = 4 if distance == 0 else 3
                self.assertEqual(cms["umi"]["exon"]["A1"]["umis"], expected_umi_exon)
                self.assertEqual(cms["umi"]["intron"]["A1"]["umis"], expected_umi_intron)
                self.assertEqual(cms["umi"]["inex"]["A1"]["umis"], expected_umi_exon + expected_umi_intron)

                for directory in (legacy, fused):
                    with pysam.AlignmentFile(directory / FINAL_BAM) as bam:
                        by_name = {}
                        for rec in bam.fetch(until_eof=True):
                            by_name.setdefault(rec.query_name, []).append(dict(rec.get_tags()))
                        for name, expected_tags in [
                            ("r2_only_exon", ("G1", "E", "CCGG")),
                            ("r2_only_intron", ("G1", "N", "GGCC")),
                            ("unplaced_r2_exon", ("G1", "E", "AACC")),
                            ("unplaced_r2_intron", ("G1", "N", "CGTA")),
                        ]:
                            self.assertEqual(len(by_name[name]), 2)
                            for tags in by_name[name]:
                                self.assertEqual((tags.get("GX"), tags.get("RE"), tags.get("UB")), expected_tags)
                        self.assertEqual(len(by_name["both_unmapped"]), 2)
                        for tags in by_name["both_unmapped"]:
                            self.assertIsNone(tags.get("GX"))
                            self.assertIsNone(tags.get("RE"))
                            self.assertEqual(tags.get("UB"), "ATAT" if distance == 0 else None)
