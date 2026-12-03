import os
import pkgutil
import subprocess
import unittest
from pathlib import Path

import mfsflow
from mfsflow.tool_runtime import resolve_mfs_accel


REQUIRED_RESOURCES = (
    "yaml/example_config.yaml",
    "yaml/manual_barcode_list.yaml",
    "yaml/auto_barcode_list.yaml",
    "report_assets/template_auto.html",
    "report_assets/template_manual.html",
    "report_assets/plotly-2.26.0.min.js",
    "report_assets/logo.png",
    "software/STAR",
    "software/featureCounts",
    "software/pigz",
    "software/samtools",
    "software/seqkit",
)
PACKAGED_ACCEL = "software/mfs-accel"


class PackageDataTests(unittest.TestCase):
    def test_required_resources_are_available_from_installed_package(self):
        for resource in REQUIRED_RESOURCES:
            with self.subTest(resource=resource):
                self.assertIsNotNone(
                    pkgutil.get_data("mfsflow", resource),
                    f"Missing packaged resource: {resource}",
                )

    def test_packaged_bioinformatics_tools_are_executable(self):
        package_dir = Path(mfsflow.__file__).resolve().parent
        for resource in REQUIRED_RESOURCES:
            if not resource.startswith("software/"):
                continue
            with self.subTest(resource=resource):
                path = package_dir / resource
                self.assertTrue(path.is_file(), f"Missing installed tool: {resource}")
                self.assertTrue(os.access(path, os.X_OK), f"Installed tool is not executable: {resource}")

    @unittest.skipUnless(os.environ.get("MFSFLOW_REQUIRE_PACKAGED_ACCEL") == "1", "requires the Linux release wheel")
    def test_release_wheel_contains_working_accelerator(self):
        self.assertIsNotNone(pkgutil.get_data("mfsflow", PACKAGED_ACCEL))
        self.assertIsNotNone(pkgutil.get_data("mfsflow", f"{PACKAGED_ACCEL}.COPYING"))
        toolkit_dir = Path(mfsflow.__file__).resolve().parent
        accelerator = toolkit_dir / PACKAGED_ACCEL
        self.assertTrue(os.access(accelerator, os.X_OK))
        self.assertEqual(resolve_mfs_accel({"toolkit_directory": toolkit_dir}), str(accelerator))
        result = subprocess.run(
            [str(accelerator), "count-dge", "--help"], check=True, capture_output=True, text=True
        )
        self.assertIn("reference_dictionary_validation", result.stdout)


if __name__ == "__main__":
    unittest.main()
