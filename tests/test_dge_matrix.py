import gzip
import os
import tempfile
import unittest
from unittest import mock

from mfsflow.scripts.dge_analysis import write_sparse_matrix


class DgeMatrixTests(unittest.TestCase):
    def test_sparse_matrix_streaming_preserves_sorted_mex_order(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            write_sparse_matrix(
                {
                    "BC2": {"G2": 2, "G1": 1},
                    "BC1": {"G2": 3, "G3": 0},
                },
                ["G1", "G2", "G3"],
                {"G1": "Gene 1", "G2": "Gene 2", "G3": "Gene 3"},
                ["BC1", "BC2"],
                tmpdir,
                "sample.exon.umi",
            )

            matrix_path = os.path.join(tmpdir, "expression", "sample.exon.umi", "matrix.mtx.gz")
            with gzip.open(matrix_path, "rt", encoding="utf-8") as handle:
                lines = [line.strip() for line in handle if line.strip() and not line.startswith("%")]

            self.assertEqual(lines[0], "3 2 3")
            self.assertEqual(lines[1:], ["2 1 3", "1 2 1", "2 2 2"])
            self.assertFalse(any(name.endswith(".tmp") for name in os.listdir(os.path.dirname(matrix_path))))

    def test_sparse_matrix_cleans_temporary_files_after_write_failure(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            with mock.patch(
                "mfsflow.scripts.dge_analysis.gzip.open",
                side_effect=OSError("disk full"),
            ):
                with self.assertRaises(OSError):
                    write_sparse_matrix(
                        {"BC1": {"G1": 1}},
                        ["G1"],
                        {"G1": "Gene 1"},
                        ["BC1"],
                        tmpdir,
                        "sample.exon.umi",
                    )

            output_dir = os.path.join(tmpdir, "expression", "sample.exon.umi")
            self.assertEqual(os.listdir(output_dir), [])

    def test_streamed_pass1_merges_batches_before_umi_correction(self):
        from contextlib import ExitStack
        from pathlib import Path
        from types import SimpleNamespace

        from mfsflow.scripts import dge_analysis as dge

        def record(umi):
            tags = {"CB": "A1", "GX": "G1", "RE": "E", "UR": umi}
            return SimpleNamespace(is_unmapped=False, get_tag=tags.__getitem__)

        with tempfile.TemporaryDirectory() as tmpdir, ExitStack() as cleanup:
            root = Path(tmpdir)
            (root / "sample.final_annot.gtf").write_text(
                'chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "G1";\n'
            )
            (root / "config").mkdir()
            (root / "config" / "expect_id_barcode.tsv").write_text("wellID\nA1\n")
            store, path = dge.open_pass1_store(tmpdir, "sample")
            cleanup.callback(dge.close_pass1_store, store, path)
            counts = dge.Pass1Counts({"A1"}, {"G1"}, True, True)
            for batch in (["ACGT", "ACGT"], ["ACGA"]):
                for umi in batch:
                    counts.add(record(umi))
                dge.store_pass1_result(store, *counts.result())
                counts.clear()
            dge.finalize_pass1_store(store)

            config = {
                "out_dir": tmpdir, "project": "sample", "make_h5ad": False,
                "counting_opts": {"Ham_Dist": 0}, "make_stats": True,
            }
            with mock.patch.object(dge, "_prepare_indexed_bam") as prepare:
                for distance, expected_umis in [(0, 2), (1, 1)]:
                    config["counting_opts"]["Ham_Dist"] = distance
                    dge.process_bam_and_matrix(None, None, config, 1, pass1_store=store)
                    for kind, expected in [("read", 3), ("umi", expected_umis)]:
                        path = root / "expression" / f"sample.exon.{kind}" / "matrix.mtx.gz"
                        with gzip.open(path, "rt") as handle:
                            self.assertEqual(handle.read().splitlines()[-1], f"1 1 {expected}")
                prepare.assert_not_called()

    def test_run_rust_dge_writes_spec_invokes_binary_and_cleans_up(self):
        import json
        from mfsflow.scripts.dge_analysis import run_rust_dge

        with tempfile.TemporaryDirectory() as tmpdir:
            seen_specs = []

            def fake_check_call(cmd):
                spec_path = cmd[cmd.index("--spec") + 1]
                with open(spec_path, "r", encoding="utf-8") as handle:
                    seen_specs.append(json.load(handle))

            with mock.patch("mfsflow.scripts.dge_analysis.subprocess.check_call", side_effect=fake_check_call):
                run_rust_dge(
                    "/usr/local/bin/mfs-accel",
                    "in.bam",
                    tmpdir,
                    "sample",
                    ["A1", "A2"],
                    ["G1"],
                    {"G1": "Gene1"},
                    1,
                    True,
                    True,
                    "read_pairs",
                    "out.ub.bam",
                    "samtools",
                    tmpdir,
                    16,
                    performance_opts={"max_dge_workers": 3},
                )

            self.assertEqual(len(seen_specs), 1)
            self.assertEqual(seen_specs[0]["barcodes"], ["A1", "A2"])
            self.assertEqual(seen_specs[0]["genes"], [["G1", "Gene1"]])
            self.assertEqual(seen_specs[0]["threads"], 3)
            self.assertFalse(any(name.endswith(".json") for name in os.listdir(tmpdir)))

    def test_pass1_counts_ignores_empty_ur_tag(self):
        from mfsflow.scripts.dge_analysis import Pass1Counts

        class FakeRead:
            is_secondary = False
            is_supplementary = False
            is_paired = True
            is_read1 = True
            is_unmapped = False

            def __init__(self, tags):
                self._tags = tags

            def get_tag(self, name):
                if name not in self._tags:
                    raise KeyError(name)
                return self._tags[name]

        counts = Pass1Counts({"A1"}, {"G1"}, count_introns=False, collect_global_umis=True)
        counts.add(FakeRead({"CB": "A1", "GX": "G1", "RE": "E", "UR": ""}))
        read_counts, umi_counts, global_umis = counts.result()
        self.assertEqual(read_counts["exon"]["A1"]["G1"], 1)
        self.assertEqual(umi_counts["exon"], {})
        self.assertEqual(global_umis, {})

    def test_load_genes_from_gtf_supports_gz_and_attribute_boundaries(self):
        from pathlib import Path
        from mfsflow.scripts.dge_analysis import load_genes_from_gtf

        gtf_content = (
            'chr1\tT\texon\t1\t100\t.\t+\t.\t'
            'ref_gene_id "WRONG_ID"; gene_id "REAL_ID"; '
            'ref_gene_name "WRONG_NAME"; gene_name_source "havana";\n'
            'chr1\tT\texon\t200\t300\t.\t+\t.\t'
            'note "text \\"; gene_id FAKE;"; gene_id=G2; ref_gene_name "WRONG2"; gene_name "alpha; beta";\n'
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            gz_path = Path(tmpdir) / "genes.gtf.gz"
            with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
                handle.write(gtf_content)
            gene_order, gene_map = load_genes_from_gtf(str(gz_path))

        self.assertEqual(gene_order, ["REAL_ID", "G2"])
        self.assertEqual(gene_map, {"REAL_ID": "REAL_ID", "G2": "alpha; beta"})

    def test_pass1_counts_r1_unmapped_with_mapped_mate_only(self):
        from types import SimpleNamespace
        from mfsflow.scripts.dge_analysis import Pass1Counts

        def make_read(is_paired, is_read1, is_unmapped, mate_is_unmapped, re_tag, ur):
            tags = {"CB": "A1", "GX": "G1", "RE": re_tag, "UR": ur}
            return SimpleNamespace(
                is_secondary=False,
                is_supplementary=False,
                is_paired=is_paired,
                is_read1=is_read1,
                is_unmapped=is_unmapped,
                mate_is_unmapped=mate_is_unmapped,
                get_tag=tags.__getitem__,
            )

        counts = Pass1Counts({"A1"}, {"G1"}, count_introns=True, collect_global_umis=True)
        # Counted: PE R1 unmapped with mapped mate (exon & intron)
        counts.add(make_read(True, True, True, False, "E", "AAAA"))
        counts.add(make_read(True, True, True, False, "N", "CCCC"))
        # Skipped: PE both unmapped, PE R2, SE unmapped
        counts.add(make_read(True, True, True, True, "E", "GGGG"))
        counts.add(make_read(True, False, False, True, "E", "TTTT"))
        counts.add(make_read(False, False, True, False, "E", "ACGT"))

        read_counts, umi_counts, global_umis = counts.result()
        self.assertEqual(read_counts["exon"]["A1"]["G1"], 1)
        self.assertEqual(read_counts["intron"]["A1"]["G1"], 1)
        self.assertEqual(dict(umi_counts["exon"]["A1"]["G1"]), {"AAAA": 1})
        self.assertEqual(dict(umi_counts["intron"]["A1"]["G1"]), {"CCCC": 1})
        self.assertEqual(dict(global_umis["A1"]), {"AAAA": 1, "CCCC": 1})

    def test_count_worker_fetches_unplaced_unmapped_records(self):
        from types import SimpleNamespace
        from mfsflow.scripts import dge_analysis as dge

        def make_read(is_unmapped, mate_is_unmapped, ur):
            tags = {"CB": "A1", "GX": "G1", "RE": "E", "UR": ur}
            return SimpleNamespace(
                is_secondary=False,
                is_supplementary=False,
                is_paired=True,
                is_read1=True,
                is_unmapped=is_unmapped,
                mate_is_unmapped=mate_is_unmapped,
                get_tag=tags.__getitem__,
            )

        fake_bam = mock.MagicMock()
        fake_bam.__enter__.return_value = fake_bam
        fake_bam.fetch.side_effect = lambda ref: (
            [make_read(False, False, "ACGT")]
            if ref == "chr1"
            else [make_read(True, False, "AACC"), make_read(True, True, "GGGG")]
        )
        fake_pysam = SimpleNamespace(AlignmentFile=mock.Mock(return_value=fake_bam))

        with mock.patch.dict("sys.modules", {"pysam": fake_pysam}), \
             mock.patch("mfsflow.scripts.dge_analysis.pysam", fake_pysam, create=True):
            read_counts, umi_counts, global_umis = dge.count_worker(
                ("in.bam", ["chr1", "__UNMAPPED__"], {"A1"}, {"G1"}, True, True)
            )

        self.assertEqual(
            [call.args[0] for call in fake_bam.fetch.call_args_list],
            ["chr1", "*"],
        )
        self.assertEqual(read_counts["exon"]["A1"]["G1"], 2)
        self.assertEqual(dict(umi_counts["exon"]["A1"]["G1"]), {"ACGT": 1, "AACC": 1})
        self.assertEqual(dict(global_umis["A1"]), {"ACGT": 1, "AACC": 1})


if __name__ == "__main__":
    unittest.main()
