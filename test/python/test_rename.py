# SPDX-License-Identifier: MPL-2.0
"""Compatibility promised by the PEM3D -> GRAIN rename."""
import importlib
import tempfile
from pathlib import Path
from types import SimpleNamespace
import unittest

from grain_dem.io import Packing, run_file
from grain_dem.runops_adapter import Adapter


class Rename(unittest.TestCase):
    def test_old_imports_share_the_new_types_and_readers(self):
        import pem3d
        import pem3d.io
        self.assertIs(pem3d.Packing, Packing)
        self.assertIs(pem3d.io.Packing, Packing)
        for name in ("io", "analysis", "export", "runops_adapter"):
            old = importlib.import_module(f"pem3d.{name}")
            new = importlib.import_module(f"grain_dem.{name}")
            for attribute in ("read_particles", "statistics", "export_beach", "Adapter"):
                if hasattr(new, attribute):
                    self.assertIs(getattr(old, attribute), getattr(new, attribute))

    def test_archived_filenames_are_read_without_modifying_them(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            legacy = root / "pem3d.toml"
            legacy.write_text("old")
            self.assertEqual(run_file(root, "grain.toml"), legacy)
            current = root / "grain.toml"
            current.write_text("new")
            self.assertEqual(run_file(root, "grain.toml"), current)
            self.assertEqual(legacy.read_text(), "old")

    def test_runops_accepts_an_old_case_and_writes_the_new_name(self):
        try:
            import runops.adapters
        except ImportError:
            self.skipTest("optional runops dependency not installed")
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "input").mkdir()
            adapter = Adapter()
            legacy = root / "input/pem3d.toml"
            legacy.write_text(adapter.case_template()["grain.toml"])
            self.assertEqual(adapter.build_command(SimpleNamespace(executable="grain-sim"), root),
                             ["grain-sim", "input/pem3d.toml"])
            adapter.render_inputs({"run.steps": 10}, root)
            self.assertTrue((root / "input/grain.toml").is_file())
            self.assertFalse(legacy.exists())
            self.assertEqual(adapter.build_command(SimpleNamespace(executable="grain-sim"), root),
                             ["grain-sim", "input/grain.toml"])


if __name__ == "__main__":
    unittest.main()
