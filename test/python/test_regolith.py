# SPDX-License-Identifier: MPL-2.0
from collections import Counter
import gzip
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from grain_dem.regolith import catalog, export_models, resources
from grain_dem.shape_conversion import convert_stl


class BundledRegolith(unittest.TestCase):
    def test_catalog_source_and_derived_hashes(self):
        entries = catalog()
        self.assertEqual(len(entries), 24)
        self.assertEqual(Counter(e["group"] for e in entries), dict(compact=8, elongated=8, flat=8))
        self.assertEqual(len({e["member"] for e in entries}), 24)
        for entry in entries:
            with self.subTest(model=entry["directory"]):
                root = resources().joinpath(entry["directory"])
                meta = json.loads(root.joinpath("provenance.json").read_text())
                self.assertEqual(entry, dict(directory=entry["directory"], **meta))
                self.assertEqual(meta["license"], "LicenseRef-NIST-Data")
                self.assertEqual(meta["modification_date"], "2026-11-18")
                raw = gzip.decompress(root.joinpath("original.stl.gz").read_bytes())
                self.assertEqual(hashlib.sha256(raw).hexdigest(), meta["original_sha256"])
                for name, digest in meta["files_sha256"].items():
                    self.assertEqual(hashlib.sha256(root.joinpath(name).read_bytes()).hexdigest(), digest)
                lines = root.joinpath("particle.clump").read_text().splitlines()
                self.assertEqual(lines[0], "GRAINCLUMP1")
                self.assertEqual(int(lines[1]), 24)
                mass = np.fromstring(lines[2], sep=" ")
                self.assertAlmostEqual(mass[0], 4 * np.pi / 3, places=10)
                np.testing.assert_allclose(mass[1:4], meta["normalized_principal_inertia"])
                beads = np.loadtxt(io.StringIO("\n".join(lines[3:])))
                self.assertTrue(np.all(beads[:, 3] > 0))
                self.assertLessEqual(float(np.max(np.linalg.norm(beads[:, :3], axis=1) + beads[:, 3])),
                                     mass[4] + 1e-8)

    def test_export_preserves_notices_and_rejects_overwrite_or_bad_ids(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            target = export_models(root / "one", "flat-08")
            for name in ("LICENSE.txt", "CITATION.txt", "particle.clump", "original.stl.gz"):
                self.assertTrue((target / name).is_file())
            self.assertIn("NIST", (target / "LICENSE.txt").read_text())
            with self.assertRaises(FileExistsError):
                export_models(target, "flat-08")
            for name in ("../compact-01", "/tmp", "nonexistent"):
                with self.assertRaises(ValueError):
                    export_models(root / "invalid", name)
            self.assertFalse((root / "invalid").exists())


@unittest.skipUnless(importlib.util.find_spec("trimesh") and importlib.util.find_spec("scipy"),
                     "requires shapes extra")
class ShapeConversion(unittest.TestCase):
    def test_units_principal_inertia_and_inverse_transform(self):
        import trimesh
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            mesh = trimesh.creation.box(extents=[2, 3, 4])
            rotation = trimesh.transformations.rotation_matrix(0.71, [1, 2, 3])
            mesh.apply_transform(rotation)
            mesh.apply_translation([10, 20, 30])
            mesh.invert()
            source = root / "box.stl"
            mesh.export(source)
            # STL stores float32; use the reloaded geometry for the frame check.
            original = trimesh.load(source, force="mesh")
            metas = []
            for units, scale in (("um", 1e-6), ("m", 1.0)):
                meta = convert_stl(source, root / units, units=units, spheres=4, resolution=20)
                metas.append(meta)
                self.assertTrue(meta["reversed_triangle_winding"])
                self.assertNotIn("dataset_doi", meta)
                self.assertNotEqual(meta["license"], "LicenseRef-NIST-Data")
                self.assertAlmostEqual(meta["normalized_volume"], 4 * np.pi / 3, places=10)
                r = meta["source_equivalent_radius_m"]
                self.assertAlmostEqual(r / scale, (24 * 3 / (4 * np.pi)) ** (1 / 3), places=5)
                expected = np.sort(24 * np.array([25, 20, 13]) / 12) * scale**5 / r**5
                np.testing.assert_allclose(meta["normalized_principal_inertia"], expected, rtol=3e-6)
                axes = np.array(meta["principal_axes_columns"])
                self.assertAlmostEqual(np.linalg.det(axes), 1, places=10)
                unit = trimesh.load(root / units / "particle_unit.obj", force="mesh", process=False)
                restored = (unit.vertices * r) @ axes.T + meta["origin_shift_m"]
                # Compare vertex sets independently of trimesh's indexing.
                from scipy.spatial import cKDTree
                distance, _ = cKDTree(original.vertices * scale).query(restored)
                self.assertLess(float(distance.max()), 1e-7 * scale)
                si = trimesh.load(root / units / "particle_si.obj", force="mesh", process=False)
                np.testing.assert_allclose(si.extents, unit.extents * r, rtol=1e-7)
            np.testing.assert_allclose(metas[0]["normalized_principal_inertia"],
                                       metas[1]["normalized_principal_inertia"], rtol=1e-10)
            with self.assertRaises(FileExistsError):
                convert_stl(source, root / "um", units="um")
            for kwargs in (dict(units="cm"), dict(units="m", spheres=0)):
                with self.assertRaises(ValueError):
                    convert_stl(source, root / "bad", **kwargs)
            opened = trimesh.Trimesh(vertices=mesh.vertices, faces=mesh.faces[:-1], process=False)
            opened.export(root / "open.stl")
            with self.assertRaisesRegex(ValueError, "closed"):
                convert_stl(root / "open.stl", root / "open", units="m")
            self.assertFalse((root / "open").exists())

    def test_measured_source_reconversion_inherits_provenance(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            # Smallest measured surface keeps this regression check inexpensive.
            entry = min(catalog(), key=lambda item: item["mesh_faces"])
            export_models(root / "input", entry["directory"])
            source = root / "input/original.stl.gz"
            with self.assertRaisesRegex(ValueError, "units disagree"):
                convert_stl(source, root / "wrong", units="m")
            meta = convert_stl(source, root / "converted", units="um", spheres=8, resolution=30)
            self.assertEqual(meta["original_sha256"], entry["original_sha256"])
            self.assertEqual(meta["member"], entry["member"])
            self.assertEqual(meta["license"], "LicenseRef-NIST-Data")
            self.assertTrue((root / "converted/LICENSE.txt").is_file())
            self.assertTrue((root / "converted/CITATION.txt").is_file())
            self.assertEqual(meta["fitting"]["spheres"], 8)
            self.assertTrue(meta["conversion_history"])
            self.assertAlmostEqual(meta["source_equivalent_radius_m"], entry["source_equivalent_radius_m"], places=15)
            np.testing.assert_allclose(meta["normalized_principal_inertia"],
                                       entry["normalized_principal_inertia"], rtol=1e-10)


if __name__ == "__main__":
    unittest.main()
