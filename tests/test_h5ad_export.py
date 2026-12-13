import importlib.util
import json
import os
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest import mock

from mfsflow.scripts.h5ad_export import _json_safe, export_h5ad


class H5adExportTests(unittest.TestCase):
    @unittest.skipUnless(importlib.util.find_spec("anndata"), "requires anndata")
    def test_manual_csr_roundtrip_and_writer_error(self):
        import anndata as ad
        import h5py
        from scipy.sparse import csr_matrix
        from mfsflow.scripts.h5ad_export import _write_h5ad_layer

        matrix = csr_matrix([[0, 9, 0], [0, 0, 0]])
        with TemporaryDirectory() as root:
            path = os.path.join(root, "sample.h5ad")
            ad.AnnData(X=matrix).write_h5ad(path)
            with h5py.File(path, "a") as handle:
                layers = handle.require_group("layers")
                _write_h5ad_layer(layers, "manual", matrix, None)
                legacy = mock.Mock()
                legacy.io.write_elem = lambda group, name, value: self.fail("incompatible writer called")
                _write_h5ad_layer(layers, "legacy", matrix, legacy)
                broken = mock.Mock()
                broken.io.write_elem.side_effect = TypeError("write failed")
                with self.assertRaisesRegex(TypeError, "write failed"):
                    _write_h5ad_layer(layers, "broken", matrix, broken)
                broken.io.write_elem.assert_called_once()
            layers = ad.read_h5ad(path).layers
            for key in ("manual", "legacy"):
                self.assertEqual(layers[key].shape, matrix.shape)
                self.assertEqual((layers[key] != matrix).nnz, 0)

    @unittest.skipUnless(importlib.util.find_spec("anndata"), "requires anndata")
    def test_fused_export_rejects_equal_shape_layers_with_reordered_axes(self):
        from mfsflow.scripts.dge_analysis import write_sparse_matrix

        for axis, genes, barcodes in (
            ("Gene", ["B", "A"], ["BC1", "BC2"]),
            ("Barcode", ["A", "B"], ["BC2", "BC1"]),
        ):
            with self.subTest(axis=axis), TemporaryDirectory() as root:
                counts = {"BC1": {"B": 5}}
                write_sparse_matrix(
                    counts, ["A", "B"], {}, ["BC1", "BC2"], root, "sample.exon.umi",
                )
                write_sparse_matrix(counts, genes, {}, barcodes, root, "sample.exon.read")
                with self.assertRaisesRegex(ValueError, f"{axis} order differs"):
                    export_h5ad(root, "sample", fused_introns=False)
                self.assertFalse(os.path.exists(os.path.join(root, "expression", "sample.h5ad")))

    def test_missing_anndata_reports_actionable_error(self):
        real_import = __import__

        def fake_import(name, *args, **kwargs):
            if name == "anndata":
                raise ImportError("missing anndata")
            return real_import(name, *args, **kwargs)

        with mock.patch("builtins.__import__", side_effect=fake_import):
            with self.assertRaisesRegex(RuntimeError, "H5AD export requires anndata"):
                export_h5ad("/tmp/does-not-matter", "project")

    def test_json_safe_converts_list_of_dict_to_json_string(self):
        config = {
            "project": "F350032621",
            "fastq_groups": [
                {"read1": "/data/r1.fq.gz", "read2": "/data/r2.fq.gz", "barcode": "ACGTACGT"},
                {"read1": "/data/r1_2.fq.gz", "read2": "/data/r2_2.fq.gz", "barcode": "TTTTAAAA"},
            ],
            "sample": {"sample_type": "discover"},
        }
        result = _json_safe(config)
        self.assertEqual(result["project"], "F350032621")
        self.assertEqual(result["sample"], {"sample_type": "discover"})
        self.assertIsInstance(result["fastq_groups"], str)
        parsed = json.loads(result["fastq_groups"])
        self.assertEqual(len(parsed), 2)
        self.assertEqual(parsed[0]["barcode"], "ACGTACGT")

    def test_json_safe_preserves_plain_list_and_scalar(self):
        result = _json_safe({"threads": 20, "stages": ["Filtering", "Mapping"]})
        self.assertEqual(result["threads"], 20)
        self.assertEqual(result["stages"], ["Filtering", "Mapping"])

    def test_export_h5ad_writes_layers_incrementally_and_validates_axes(self):
        from types import SimpleNamespace

        events = []

        class FakeMatrix:
            def __init__(self, tag):
                self.tag = tag
                self.T = self

            def tocsr(self):
                events.append(("tocsr", self.tag))
                return self

        class FakeH5Group(dict):
            def __init__(self):
                super().__init__()
                self.attrs = {}

        class FakeH5File:
            def __init__(self, path, mode):
                self.path = path
                self.mode = mode
                self.groups = {"layers": FakeH5Group()}

            def __enter__(self):
                return self

            def __exit__(self, *_args):
                return False

            def __contains__(self, key):
                return key in self.groups

            def __getitem__(self, key):
                return self.groups[key]

        def fake_write_elem(group, key, matrix, **_kwargs):
            events.append(("write_layer", key, matrix.tag))
            group[key] = matrix

        class FakeAnnData:
            def __init__(self, X, obs, var):
                self.X = X
                self.obs = obs
                self.var = var
                self.layers = {}
                self.uns = {}

            def write_h5ad(self, path, **_kwargs):
                events.append(("write_h5ad", sorted(self.layers.keys())))
                with open(path, "wb") as handle:
                    handle.write(b"h5ad")

        fake_ad = SimpleNamespace(
            AnnData=FakeAnnData,
            io=SimpleNamespace(write_elem=fake_write_elem),
        )
        fake_h5py = SimpleNamespace(File=FakeH5File)
        fake_pd = SimpleNamespace(
            DataFrame=lambda *a, **kw: SimpleNamespace(index=SimpleNamespace(name=None))
        )
        fake_scipy_io = SimpleNamespace()

        def fake_read_mex(matrix_dir):
            name = os.path.basename(matrix_dir)
            events.append(("read_mex", name))
            genes = [("G1", "Gene1", "Gene Expression")]
            barcodes = ["BC1"]
            if name.endswith("exon.read"):
                barcodes = ["BC2"]
            return FakeMatrix(name), genes, barcodes

        with TemporaryDirectory() as root:
            expr = os.path.join(root, "expression")
            for mtype in ("exon.umi", "exon.read"):
                os.makedirs(os.path.join(expr, f"sample.{mtype}"))

            with mock.patch.dict(
                "sys.modules",
                {
                    "anndata": fake_ad,
                    "h5py": fake_h5py,
                    "pandas": fake_pd,
                    "scipy": SimpleNamespace(io=fake_scipy_io),
                    "scipy.io": fake_scipy_io,
                },
            ), mock.patch("mfsflow.scripts.h5ad_export._matrix_dir_exists", return_value=True), \
                 mock.patch("mfsflow.scripts.h5ad_export._read_mex", side_effect=fake_read_mex):
                with self.assertRaisesRegex(ValueError, "Barcode order differs"):
                    export_h5ad(root, "sample", fused_introns=False)

            self.assertEqual(
                events[:3],
                [
                    ("read_mex", "sample.exon.umi"),
                    ("tocsr", "sample.exon.umi"),
                    ("write_h5ad", ["exon_umi"]),
                ],
            )
            self.assertFalse(os.path.exists(os.path.join(expr, "sample.h5ad")))
            self.assertFalse(any(name.endswith(".tmp") for name in os.listdir(expr)))

    @unittest.skipUnless(importlib.util.find_spec("anndata"), "requires anndata")
    def test_export_h5ad_incremental_roundtrip_matches_all_layers(self):
        import anndata as ad
        from mfsflow.scripts.dge_analysis import write_sparse_matrix

        with TemporaryDirectory() as root:
            for suffix, val in [("exon.umi", 1), ("exon.read", 2), ("inex.umi", 3)]:
                write_sparse_matrix(
                    {"BC1": {"G1": val}}, ["G1"], {"G1": "Gene1"}, ["BC1"], root, f"sample.{suffix}",
                )
            out_path = export_h5ad(root, "sample")
            loaded = ad.read_h5ad(out_path)
            self.assertEqual(int(loaded.X[0, 0]), 3)
            self.assertEqual(int(loaded.layers["exon_umi"][0, 0]), 1)
            self.assertEqual(int(loaded.layers["exon_read"][0, 0]), 2)
            self.assertEqual(int(loaded.layers["inex_umi"][0, 0]), 3)
            for key in ("exon_read", "exon.read"):
                loaded = ad.read_h5ad(export_h5ad(root, "sample", main_matrix=key))
                self.assertEqual(loaded.uns["main_matrix"], "exon_read")
                self.assertEqual(int(loaded.X[0, 0]), 2)


if __name__ == "__main__":
    unittest.main()
