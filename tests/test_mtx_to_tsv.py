import errno
import gzip
import importlib.util
from pathlib import Path
import tempfile
import unittest
from unittest import mock

HAS_SCIPY = (
    importlib.util.find_spec("numpy") is not None
    and importlib.util.find_spec("scipy") is not None
)

if HAS_SCIPY:
    from mfsflow.scripts import mtx_to_tsv


def _write_text(path, text):
    if path.suffix.lower() == ".gz":
        with gzip.open(path, "wt", encoding="utf-8", newline="\n") as handle:
            handle.write(text)
    else:
        with path.open("w", encoding="utf-8", newline="\n") as handle:
            handle.write(text)


def _read_tsv(path):
    with path.open("r", encoding="utf-8") as handle:
        return [line.rstrip("\n").split("\t") for line in handle]


@unittest.skipUnless(HAS_SCIPY, "numpy and scipy are required")
class MtxToTsvTests(unittest.TestCase):
    def _build_fixture(
        self,
        root,
        *,
        gzipped=True,
        features_name="features.tsv",
        features_lines=None,
        barcodes_lines=None,
        mtx_entries=None,
        gtf_lines=None,
    ):
        matrix_dir = root / "mex"
        matrix_dir.mkdir(parents=True, exist_ok=True)
        suffix = ".gz" if gzipped else ""

        if features_lines is None:
            features_lines = [
                "ENSG000001\tACTB\tGene Expression",
                "ENSG000002\tGAPDH\tGene Expression",
                "ENSG000003\tZERO_GENE\tGene Expression",
            ]
        if barcodes_lines is None:
            barcodes_lines = ["BC1\tW1", "BC2\tW2", "BC3\tW3"]
        if mtx_entries is None:
            # 3 genes x 3 barcodes:
            # ENSG000001: BC1=2, BC2=0, BC3=1
            # ENSG000002: BC1=4, BC2=0, BC3=0
            # ENSG000003: all-zero (and intentionally absent from GTF)
            mtx_entries = [
                (1, 1, 2),
                (1, 3, 1),
                (2, 1, 4),
            ]
        if gtf_lines is None:
            # ENSG000001: chr1(+) 100-299 (200bp) merged with 250-599 => 100-599 (500bp)
            # ENSG000002: chr1(+) 1000-1499 (500bp) and 2000-2499 (500bp) => 1000bp
            gtf_lines = [
                "# comment line",
                'chr1\tHAVANA\texon\t100\t299\t.\t+\t.\tgene_id "ENSG000001"; gene_name "ACTB";',
                'chr1\tHAVANA\texon\t250\t599\t.\t+\t.\tgene_id "ENSG000001"; gene_name "ACTB";',
                'chr1\tHAVANA\tgene\t100\t599\t.\t+\t.\tgene_id "ENSG000001"; gene_name "ACTB";',
                'chr1\tHAVANA\texon\t1000\t1499\t.\t+\t.\tgene_id "ENSG000002"; gene_name "GAPDH";',
                'chr1\tHAVANA\texon\t2000\t2499\t.\t+\t.\tgene_id "ENSG000002"; gene_name "GAPDH";',
            ]

        mtx_header = [
            "%%MatrixMarket matrix coordinate integer general",
            "%",
            f"{len(features_lines)} {len(barcodes_lines)} {len(mtx_entries)}",
        ]
        mtx_body = [f"{r} {c} {v}" for r, c, v in mtx_entries]
        _write_text(matrix_dir / f"matrix.mtx{suffix}", "\n".join(mtx_header + mtx_body) + "\n")
        _write_text(matrix_dir / f"{features_name}{suffix}", "\n".join(features_lines) + "\n")
        _write_text(matrix_dir / f"barcodes.tsv{suffix}", "\n".join(barcodes_lines) + "\n")

        gtf_path = root / f"genes.gtf{suffix}"
        _write_text(gtf_path, "\n".join(gtf_lines) + "\n")
        return matrix_dir, gtf_path

    def test_counting_and_tsv_share_gtf_attribute_rules(self):
        from mfsflow.scripts.dge_analysis import load_genes_from_gtf, write_sparse_matrix
        from mfsflow.scripts.run_featurecounts import parse_gtf_and_create_saf

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gtf = root / "genes.gtf.gz"
            _write_text(
                gtf,
                'chr1\tT\texon\t1\t500\t.\t+\t.\tgene_id=G1; gene_name "alpha; beta";\n'
                'chr1\tT\texon\t1001\t2000\t.\t+\t.\tref_gene_id "WRONG"; gene_id G2;\n',
            )
            saf, names = parse_gtf_and_create_saf(gtf, str(root / "genes"))
            self.assertEqual(names, {"G1": "alpha; beta", "G2": "G2"})
            self.assertEqual(
                [line[0] for line in _read_tsv(Path(saf))[1:]], ["G1", "G2"]
            )
            order, gene_map = load_genes_from_gtf(gtf)
            self.assertEqual(gene_map, names)
            write_sparse_matrix({"BC1": {"G1": 1, "G2": 1}}, order, gene_map, ["BC1"], root, "mex")

            out = root / "tables"
            mtx_to_tsv.export_tables(root / "expression" / "mex", gtf, out)
            self.assertEqual(_read_tsv(out / "count.tsv")[1:], [["G1", "alpha; beta", "1"], ["G2", "G2", "1"]])
            self.assertEqual(_read_tsv(out / "fpkm.tsv")[1][2], "1000000")
            self.assertAlmostEqual(float(_read_tsv(out / "tpm.tsv")[1][2]), 2e6 / 3, places=3)

    def test_exports_count_fpkm_and_tpm_with_gene_id_and_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix_dir, gtf_path = self._build_fixture(root, gzipped=True)
            outdir = root / "out"

            mtx_to_tsv.export_tables(matrix_dir, gtf_path, outdir)

            count_rows = _read_tsv(outdir / "count.tsv")
            fpkm_rows = _read_tsv(outdir / "fpkm.tsv")
            tpm_rows = _read_tsv(outdir / "tpm.tsv")

            expected_header = ["gene_id", "gene_name", "BC1", "BC2", "BC3"]
            self.assertEqual(count_rows[0], expected_header)
            self.assertEqual(fpkm_rows[0], expected_header)
            self.assertEqual(tpm_rows[0], expected_header)

            self.assertEqual(
                count_rows[1:],
                [
                    ["ENSG000001", "ACTB", "2", "0", "1"],
                    ["ENSG000002", "GAPDH", "4", "0", "0"],
                    ["ENSG000003", "ZERO_GENE", "0", "0", "0"],
                ],
            )

            # BC1: total=6, ENSG1 length=500bp (RPK=4), ENSG2 length=1000bp (RPK=4) -> rpk_total=8
            #   FPKM: ENSG1 = 4 * 1e6 / 6 = 666666.6667, ENSG2 = 666666.6667
            #   TPM:  ENSG1 = 4 * 1e6 / 8 = 500000, ENSG2 = 500000
            # BC2: all zero
            # BC3: total=1, ENSG1 length=500bp (RPK=2) -> FPKM = 2e6, TPM = 1e6
            self.assertAlmostEqual(float(fpkm_rows[1][2]), 4.0 * 1e6 / 6.0, places=3)
            self.assertAlmostEqual(float(fpkm_rows[2][2]), 4.0 * 1e6 / 6.0, places=3)
            self.assertEqual(fpkm_rows[1][3], "0")
            self.assertEqual(fpkm_rows[2][3], "0")
            self.assertAlmostEqual(float(fpkm_rows[1][4]), 2.0 * 1e6, places=3)
            self.assertEqual(fpkm_rows[3], ["ENSG000003", "ZERO_GENE", "0", "0", "0"])

            self.assertAlmostEqual(float(tpm_rows[1][2]), 500000.0, places=6)
            self.assertAlmostEqual(float(tpm_rows[2][2]), 500000.0, places=6)
            self.assertEqual(tpm_rows[1][3], "0")
            self.assertAlmostEqual(float(tpm_rows[1][4]), 1000000.0, places=6)
            self.assertEqual(tpm_rows[3], ["ENSG000003", "ZERO_GENE", "0", "0", "0"])

    def test_gene_name_fallbacks_and_duplicates(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix_dir, gtf_path = self._build_fixture(
                root,
                gzipped=False,
                features_name="genes.tsv",
                features_lines=[
                    "ENSG000001\tSHARED",
                    "ENSG000002\t   ",
                    "ENSG000003",
                    "ENSG000004\tSHARED",
                ],
                barcodes_lines=["BC1"],
                mtx_entries=[(1, 1, 1), (2, 1, 1)],
                gtf_lines=[
                    'chr1\tHAVANA\texon\t1\t1000\t.\t+\t.\tgene_id "ENSG000001";',
                    'chr1\tHAVANA\texon\t1\t1000\t.\t+\t.\tgene_id "ENSG000002";',
                ],
            )
            outdir = root / "out"
            mtx_to_tsv.export_tables(matrix_dir, gtf_path, outdir)

            count_rows = _read_tsv(outdir / "count.tsv")
            self.assertEqual(
                [(r[0], r[1]) for r in count_rows[1:]],
                [
                    ("ENSG000001", "SHARED"),
                    ("ENSG000002", "ENSG000002"),
                    ("ENSG000003", "ENSG000003"),
                    ("ENSG000004", "SHARED"),
                ],
            )

    def test_validation_errors_and_existing_output_protection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # 1. Expressed gene missing from GTF
            m1, g1 = self._build_fixture(
                root / "missing_exon",
                mtx_entries=[(3, 1, 2)],
            )
            with self.assertRaisesRegex(ValueError, "no exons"):
                mtx_to_tsv.export_tables(m1, g1, root / "out1")

            # 2. Non-Gene Expression feature type
            m2, g2 = self._build_fixture(
                root / "bad_type",
                features_lines=["ENSG000001\tACTB\tAntibody Capture"],
                barcodes_lines=["BC1"],
                mtx_entries=[(1, 1, 1)],
            )
            with self.assertRaisesRegex(ValueError, "Gene Expression"):
                mtx_to_tsv.export_tables(m2, g2, root / "out2")

            # 3. Duplicate gene_id
            m3, g3 = self._build_fixture(
                root / "dup_id",
                features_lines=[
                    "ENSG000001\tACTB\tGene Expression",
                    "ENSG000001\tACTB2\tGene Expression",
                ],
                barcodes_lines=["BC1"],
                mtx_entries=[(1, 1, 1)],
            )
            with self.assertRaisesRegex(ValueError, "duplicate IDs"):
                mtx_to_tsv.export_tables(m3, g3, root / "out3")

            # 4. Existing output file is never overwritten
            m4, g4 = self._build_fixture(root / "existing")
            out4 = root / "out4"
            out4.mkdir()
            (out4 / "tpm.tsv").write_text("keep", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                mtx_to_tsv.export_tables(m4, g4, out4)
            self.assertEqual((out4 / "tpm.tsv").read_text(encoding="utf-8"), "keep")

    def test_publish_falls_back_to_replace_when_hardlink_unsupported(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix_dir, gtf_path = self._build_fixture(root, gzipped=False)
            outdir = root / "out"

            def unsupported_link(_src, _dst):
                raise OSError(errno.EOPNOTSUPP, "Operation not supported")

            with mock.patch("mfsflow.scripts.mtx_to_tsv.os.link", side_effect=unsupported_link):
                mtx_to_tsv.export_tables(matrix_dir, gtf_path, outdir)

            for name in mtx_to_tsv.OUTPUTS:
                self.assertTrue((outdir / name).is_file())


if __name__ == "__main__":
    unittest.main()
