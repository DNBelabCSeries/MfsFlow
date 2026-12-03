import gzip
import json
import os
import tempfile
import unittest
import importlib.util
from types import SimpleNamespace
from unittest import mock

from mfsflow.path_layout import expression_dir, stage_state_dir, stats_dir
from mfsflow.stage_state import (
    _quickcheck_bams,
    _validate_gzip,
    _validate_h5ad,
    invalidate_stage_success,
    record_stage_success,
    validate_resume_inputs,
    validate_stage_manifest,
)
from mfsflow.stages import COUNTING, FILTERING, MAPPING


class StageStateTests(unittest.TestCase):
    def make_runtime(self, outdir):
        return SimpleNamespace(
            project="sample",
            out_dir=outdir,
            tmp_merge_path=os.path.join(outdir, "intermediate", "tmp_merge"),
            config={
                "make_stats": True,
                "make_h5ad": False,
                "counting_opts": {"introns": False},
            },
            which_stage=COUNTING,
        )

    @staticmethod
    def write_mex_bundle(
        outdir,
        rows=2,
        columns=2,
        feature_rows=None,
        barcode_rows=None,
        entry="1 1 1",
        declared_entries=1,
    ):
        bundles = [
            os.path.join(expression_dir(outdir), "sample.exon.umi"),
            os.path.join(expression_dir(outdir), "sample.exon.read"),
        ]
        for bundle in bundles:
            os.makedirs(bundle)
        feature_rows = feature_rows if feature_rows is not None else rows
        barcode_rows = barcode_rows if barcode_rows is not None else columns
        for bundle in bundles:
            with gzip.open(os.path.join(bundle, "matrix.mtx.gz"), "wt") as handle:
                handle.write("%%MatrixMarket matrix coordinate integer general\n")
                handle.write("%\n")
                handle.write(f"{rows} {columns} {declared_entries}\n{entry}\n")
            with gzip.open(os.path.join(bundle, "features.tsv.gz"), "wt") as handle:
                for index in range(feature_rows):
                    handle.write(f"gene{index}\tGene {index}\tGene Expression\n")
            with gzip.open(os.path.join(bundle, "barcodes.tsv.gz"), "wt") as handle:
                for index in range(barcode_rows):
                    handle.write(f"BC{index}\n")
        os.makedirs(stats_dir(outdir), exist_ok=True)
        with open(os.path.join(stats_dir(outdir), "sample.read_stats.json"), "w") as f:
            json.dump({"read_stats": {}, "coverage_umi": [0]*100, "coverage_int": [0]*100}, f)
        return bundles[0]

    def test_filtering_quickcheck_allows_unmapped_header(self):
        runtime = SimpleNamespace(tools=SimpleNamespace(samtools="/tools/samtools"))
        completed = SimpleNamespace(returncode=0, stdout="")
        with mock.patch("mfsflow.stage_state.os.path.isfile", return_value=True), \
             mock.patch("mfsflow.stage_state.os.access", return_value=True), \
             mock.patch("mfsflow.stage_state.subprocess.run", return_value=completed) as run:
            _quickcheck_bams(runtime, ["/tmp/raw.tagged.bam"], unmapped=True)

        self.assertEqual(
            run.call_args.args[0],
            ["/tools/samtools", "quickcheck", "-v", "-u", "/tmp/raw.tagged.bam"],
        )

    @staticmethod
    @unittest.skipUnless(importlib.util.find_spec("pysam"), "pysam is not installed")
    def _write_no_sq_bam(path):
        """Write a valid BAM whose header has no @SQ lines (mimics fqfilter output)."""
        import pysam
        header = {"HD": {"VN": "1.6", "SO": "unsorted"}}
        with pysam.AlignmentFile(path, "wb", header=header) as bam:
            a = pysam.AlignedSegment()
            a.query_name = "read1"
            a.flag = 4
            a.query_sequence = "ACGT"
            a.query_qualities = [30, 30, 30, 30]
            bam.write(a)

    def test_quickcheck_pysam_fallback_when_samtools_missing(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            bam = os.path.join(tmpdir, "raw.tagged.bam")
            self._write_no_sq_bam(bam)
            runtime = SimpleNamespace(tools=SimpleNamespace(samtools=None))
            _quickcheck_bams(runtime, [bam], unmapped=True)

    def test_mapped_quickcheck_uses_pysam_when_samtools_missing(self):
        runtime = SimpleNamespace(tools=SimpleNamespace(samtools=None))
        with mock.patch("mfsflow.stage_state._pysam_validate_bams") as fallback:
            _quickcheck_bams(runtime, ["/tmp/aligned.bam"])

        fallback.assert_called_once_with(["/tmp/aligned.bam"])

    def test_quickcheck_pysam_fallback_when_samtools_old_rejects_u_flag(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            bam = os.path.join(tmpdir, "raw.tagged.bam")
            self._write_no_sq_bam(bam)
            runtime = SimpleNamespace(tools=SimpleNamespace(samtools="/tools/samtools"))
            completed = SimpleNamespace(returncode=2, stdout="unknown option -u")
            with mock.patch("mfsflow.stage_state.os.path.isfile", return_value=True), \
                 mock.patch("mfsflow.stage_state.os.access", return_value=True), \
                 mock.patch("mfsflow.stage_state.subprocess.run", return_value=completed):
                _quickcheck_bams(runtime, [bam], unmapped=True)

    def test_quickcheck_pysam_fallback_rejects_corrupt_bam(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            bam = os.path.join(tmpdir, "raw.tagged.bam")
            self._write_no_sq_bam(bam)
            with open(bam, "rb") as handle:
                data = handle.read()
            with open(bam, "wb") as handle:
                handle.write(data[: len(data) // 2])
            runtime = SimpleNamespace(tools=SimpleNamespace(samtools=None))
            with self.assertRaisesRegex(RuntimeError, "BAM integrity check failed"):
                _quickcheck_bams(runtime, [bam], unmapped=True)

    def test_filtering_manifest_uses_unmapped_quickcheck_mode(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            os.makedirs(runtime.tmp_merge_path)
            bam = os.path.join(runtime.tmp_merge_path, "sample.part_001.raw.tagged.bam")
            with open(bam, "wb") as handle:
                handle.write(b"BAM")
            with mock.patch("mfsflow.stage_state._quickcheck_bams") as quickcheck:
                record_stage_success(runtime, FILTERING)

            self.assertTrue(quickcheck.call_args.kwargs["unmapped"])

    def test_mapping_success_writes_manifest_and_marker(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            bam = os.path.join(tmpdir, "sample.filtered.tagged.umi.Aligned.out.bam")
            with open(bam, "wb") as handle:
                handle.write(b"BAM")

            with mock.patch("mfsflow.stage_state._quickcheck_bams"):
                manifest = record_stage_success(runtime, MAPPING)
            marker = os.path.join(stage_state_dir(tmpdir), "Mapping.success")
            self.assertTrue(os.path.exists(marker))
            payload = json.loads(manifest.read_text())
            self.assertEqual(payload["status"], "success")
            self.assertEqual(payload["artifacts"][0]["size_bytes"], 3)

            invalidate_stage_success(runtime, MAPPING)
            self.assertFalse(manifest.exists())
            self.assertFalse(os.path.exists(marker))

    def test_mapping_success_rejects_empty_required_bam(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            open(os.path.join(tmpdir, "sample.filtered.tagged.umi.Aligned.out.bam"), "wb").close()
            with self.assertRaisesRegex(RuntimeError, "missing or empty"):
                record_stage_success(runtime, MAPPING)

    def test_counting_success_validates_complete_mex_bundle(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            self.write_mex_bundle(tmpdir)

            manifest = record_stage_success(runtime, COUNTING)
            self.assertTrue(manifest.exists())
            validate_stage_manifest(runtime, COUNTING)

    def test_counting_requires_valid_qc_for_success_and_resume(self):
        with tempfile.TemporaryDirectory() as directory:
            runtime = self.make_runtime(directory)
            self.write_mex_bundle(directory)
            path = os.path.join(stats_dir(directory), "sample.read_stats.json")
            manifest = record_stage_success(runtime, COUNTING)
            self.assertIn(path, [a["path"] for a in json.loads(manifest.read_text())["artifacts"]])
            runtime.which_stage = "Summarising"
            os.unlink(path)
            with self.assertRaisesRegex(RuntimeError, "rerun Counting"):
                validate_resume_inputs(runtime)
            invalidate_stage_success(runtime, COUNTING)
            with open(path, "w") as handle:
                json.dump({"read_stats": {}}, handle)
            with self.assertRaisesRegex(RuntimeError, "coverage_umi"):
                validate_resume_inputs(runtime)
            with self.assertRaisesRegex(RuntimeError, "coverage_umi"):
                record_stage_success(runtime, COUNTING)
            runtime.config["make_stats"] = False
            os.unlink(path)
            record_stage_success(runtime, COUNTING)

    def test_counting_rejects_mex_dimension_mismatch(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            self.write_mex_bundle(tmpdir, rows=2, columns=2, feature_rows=1)

            with self.assertRaisesRegex(RuntimeError, "dimensions do not match"):
                record_stage_success(runtime, COUNTING)

    def test_counting_rejects_cross_bundle_dimension_mismatch(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            self.write_mex_bundle(tmpdir)
            second_matrix = os.path.join(
                expression_dir(tmpdir), "sample.exon.read", "matrix.mtx.gz"
            )
            with gzip.open(second_matrix, "wt") as handle:
                handle.write("%%MatrixMarket matrix coordinate integer general\n")
                handle.write("%\n3 2 1\n1 1 1\n")
            second_features = os.path.join(
                expression_dir(tmpdir), "sample.exon.read", "features.tsv.gz"
            )
            with gzip.open(second_features, "wt") as handle:
                for index in range(3):
                    handle.write(f"gene{index}\tGene {index}\tGene Expression\n")

            with self.assertRaisesRegex(RuntimeError, "do not share dimensions"):
                record_stage_success(runtime, COUNTING)

    def test_counting_rejects_invalid_h5ad(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            self.write_mex_bundle(tmpdir)
            h5ad = os.path.join(expression_dir(tmpdir), "sample.h5ad")
            with open(h5ad, "wb") as handle:
                handle.write(b"not an hdf5 file")

            with self.assertRaisesRegex(RuntimeError, "not a valid HDF5 file"):
                record_stage_success(runtime, COUNTING)

    def test_counting_rejects_garbage_matrix_value_on_resume(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            bundle = self.write_mex_bundle(tmpdir, entry="1 1 garbage")

            record_stage_success(runtime, COUNTING)
            with self.assertRaisesRegex(RuntimeError, "invalid Matrix Market value"):
                validate_stage_manifest(runtime, COUNTING)

    def test_h5ad_validation_checks_structure_and_dimensions(self):
        h5py = importlib.util.find_spec("h5py")
        if h5py is None:
            self.skipTest("h5py is not installed")
        import h5py as h5

        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "sample.h5ad")
            with h5.File(path, "w") as handle:
                handle.create_dataset("X", data=[[1, 0], [0, 2]])
                obs = handle.create_group("obs")
                obs.attrs["_index"] = "_index"
                obs.create_dataset("_index", data=[b"cell1", b"cell2"])
                var = handle.create_group("var")
                var.attrs["_index"] = "_index"
                var.create_dataset("_index", data=[b"gene1", b"gene2"])

            _validate_h5ad(path)

    def test_counting_requires_intron_bundles_when_enabled(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            runtime.config["counting_opts"]["introns"] = True
            self.write_mex_bundle(tmpdir)

            with self.assertRaisesRegex(RuntimeError, "missing required expression matrix"):
                record_stage_success(runtime, COUNTING)

    def test_resume_validates_matrix_indices_and_nnz(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            self.write_mex_bundle(tmpdir, entry="3 1 1")

            record_stage_success(runtime, COUNTING)
            with self.assertRaisesRegex(RuntimeError, "index out of range"):
                validate_stage_manifest(runtime, COUNTING)

    def test_summarising_resume_validates_all_mex_files(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            runtime.which_stage = "Summarising"
            bundle = self.write_mex_bundle(tmpdir)
            with gzip.open(os.path.join(bundle, "features.tsv.gz"), "at") as handle:
                handle.write("partial\n")

            with self.assertRaisesRegex(RuntimeError, "dimensions do not match"):
                validate_resume_inputs(runtime)

    def test_manifest_validation_rejects_changed_artifact(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            bam = os.path.join(tmpdir, "sample.filtered.tagged.umi.Aligned.out.bam")
            with open(bam, "wb") as handle:
                handle.write(b"BAM")

            with mock.patch("mfsflow.stage_state._quickcheck_bams"):
                record_stage_success(runtime, MAPPING)
                with open(bam, "ab") as handle:
                    handle.write(b"changed")
                with self.assertRaisesRegex(RuntimeError, "size changed"):
                    validate_stage_manifest(runtime, MAPPING)

    def test_manifest_validation_missing_artifact_advises_rerun_from_filtering(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            bam = os.path.join(tmpdir, "sample.filtered.tagged.umi.Aligned.out.bam")
            with open(bam, "wb") as handle:
                handle.write(b"BAM")

            with mock.patch("mfsflow.stage_state._quickcheck_bams"):
                record_stage_success(runtime, MAPPING)
                os.remove(bam)
                with self.assertRaisesRegex(RuntimeError, "missing or empty"):
                    validate_stage_manifest(runtime, MAPPING)

    def test_manifest_validation_allows_resume_stage_change(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            runtime.config["which_Stage"] = "Filtering"
            bam = os.path.join(tmpdir, "sample.filtered.tagged.umi.Aligned.out.bam")
            with open(bam, "wb") as handle:
                handle.write(b"BAM")

            with mock.patch("mfsflow.stage_state._quickcheck_bams"):
                record_stage_success(runtime, MAPPING)
                runtime.config["which_Stage"] = "Mapping"
                validate_stage_manifest(runtime, MAPPING)

    def test_manifest_validation_allows_resume_thread_and_tmp_changes(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            runtime.config.update({"num_threads": 8, "performance_opts": {"tmp_root": "/tmp/a"}})
            bam = os.path.join(tmpdir, "sample.filtered.tagged.umi.Aligned.out.bam")
            with open(bam, "wb") as handle:
                handle.write(b"BAM")

            with mock.patch("mfsflow.stage_state._quickcheck_bams"):
                record_stage_success(runtime, MAPPING)
                runtime.config["num_threads"] = 20
                runtime.config["performance_opts"]["tmp_root"] = "/tmp/b"
                runtime.config["performance_opts"].update(bam_sort_threads=4, bam_sort_memory_mb=256)
                validate_stage_manifest(runtime, MAPPING)

    def test_manifest_validation_accepts_stats_disabled_noop(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = self.make_runtime(tmpdir)
            runtime.config["make_stats"] = False
            with mock.patch("mfsflow.stage_state.stage_artifacts", return_value=[]):
                record_stage_success(runtime, "Summarising")
                payload = validate_stage_manifest(runtime, "Summarising")
            self.assertEqual(payload["artifacts"], [])

    def test_validate_gzip_accepts_valid_small_file(self):
        import gzip

        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "valid.mtx.gz")
            with gzip.open(path, "wt") as handle:
                handle.write("1 2 3\n")
            _validate_gzip(path, "matrix")  # should not raise

    def test_validate_gzip_rejects_empty_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "empty.mtx.gz")
            open(path, "wb").close()
            with self.assertRaisesRegex(RuntimeError, "empty"):
                _validate_gzip(path, "matrix")

    def test_validate_gzip_rejects_non_gzip(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "bad.mtx.gz")
            with open(path, "wb") as handle:
                handle.write(b"not gzip")
            with self.assertRaisesRegex(RuntimeError, "corrupt or unreadable"):
                _validate_gzip(path, "matrix")

    def test_validate_gzip_large_file_light_check_only_samples(self):
        import gzip

        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "big.mtx.gz")
            with gzip.open(path, "wb") as handle:
                handle.write(b"x" * 4096)
            # Force the large-file branch by shrinking the full-check threshold,
            # then assert the file is still accepted.
            with mock.patch("mfsflow.stage_state._GZIP_FULL_CHECK_MAX_BYTES", 64):
                _validate_gzip(path, "matrix", full_check=False)  # should not raise

    def test_validate_gzip_full_check_rejects_truncated_large_file(self):
        import gzip
        import os

        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "truncated.mtx.gz")
            with gzip.open(path, "wb") as handle:
                handle.write(os.urandom(4096))
            with open(path, "rb") as handle:
                data = handle.read()
            with open(path, "wb") as handle:
                handle.write(data[:-8])

            with mock.patch("mfsflow.stage_state._GZIP_FULL_CHECK_MAX_BYTES", 64):
                with self.assertRaisesRegex(RuntimeError, "corrupt or unreadable"):
                    _validate_gzip(path, "matrix", full_check=True)

    def test_streaming_unused_bc_stats_belongs_to_mapping_manifest_and_validates(self):
        from types import SimpleNamespace
        from mfsflow.stage_state import record_stage_success, validate_stage_manifest, stage_artifacts
        from mfsflow.stages import FILTERING, MAPPING

        with tempfile.TemporaryDirectory() as tmpdir:
            out_dir = os.path.join(tmpdir, "XPRESS_PROCESSING")
            tmp_dir = os.path.join(out_dir, "intermediate", "tmp_merge")
            stats_root = os.path.join(out_dir, "stats")
            os.makedirs(tmp_dir)
            os.makedirs(stats_root)
            umi_bam = os.path.join(out_dir, "sample.filtered.tagged.umi.Aligned.out.bam")
            unused_stats = os.path.join(stats_root, "sample.unused_bc_stats.json")
            with open(umi_bam, "wb") as handle:
                handle.write(b"BAM")
            with open(unused_stats, "w", encoding="utf-8") as handle:
                handle.write('{"unused_bc_reads": 1200}')

            runtime = SimpleNamespace(
                project="sample",
                out_dir=out_dir,
                tmp_merge_path=tmp_dir,
                tools=SimpleNamespace(samtools=None),
                config={
                    "performance_opts": {
                        "stream_bc_correction": True,
                        "drop_unassigned_bc": True,
                    }
                },
            )
            self.assertNotIn(unused_stats, stage_artifacts(runtime, FILTERING))
            self.assertIn(unused_stats, stage_artifacts(runtime, MAPPING))

            with mock.patch("mfsflow.stage_state._quickcheck_bams"):
                record_stage_success(runtime, MAPPING)
                validate_stage_manifest(runtime, MAPPING)
                os.unlink(unused_stats)
                with self.assertRaisesRegex(RuntimeError, "missing or empty"):
                    validate_stage_manifest(runtime, MAPPING)


if __name__ == "__main__":
    unittest.main()
