# SPDX-License-Identifier: MPL-2.0
"""Scientific geometry/time checks; rendering dependencies are not needed here."""

import csv
import importlib.util
import json
from pathlib import Path
import struct
import sys
import tempfile
import unittest

import numpy as np

from grain_dem.export import dumps_toml

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("visualize_packing", ROOT / "tools/visualize_packing.py")
viewer = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = viewer
SPEC.loader.exec_module(viewer)


class Visualization(unittest.TestCase):
    def test_sphere_is_closed_and_outward(self):
        vertices, faces = viewer.sphere_mesh()
        np.testing.assert_allclose(np.linalg.norm(vertices, axis=1), 1, atol=2e-15)
        polygons = vertices[faces]
        normals = np.cross(polygons[:, 1]-polygons[:, 0], polygons[:, 2]-polygons[:, 0])
        self.assertTrue(np.all(np.sum(normals*polygons.mean(axis=1), axis=1) > 0))
        edges = np.sort(np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1)
        distinct, counts = np.unique(edges, axis=0, return_counts=True)
        np.testing.assert_array_equal(counts, 2)
        self.assertEqual(len(vertices)-len(distinct)+len(faces), 2)

    def setup_trajectory(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        directory = Path(temporary.name)
        (directory / "snapshots").mkdir()
        config = {"run": {"dt": 0.1, "steps": 10},
                  "domain": {"lengths": [10., 10., 0.], "periodic_axes": ["x", "y"], "floor_offset": 0.},
                  "deposition": {"mode": "settle_then_adhere"}}
        (directory / "grain.toml").write_text(dumps_toml(config))
        (directory / "summary.json").write_text(json.dumps({"steps": 10, "time_s": 1., "status": "converged"}))
        (directory / "grain.log").write_text("Adhesion enabled after settling at step 5\n")
        (directory / "contacts.csv").write_text("i,j,sx,sy,sz,nx,ny,nz,overlap,fn,ftx,fty,ftz\n")
        (directory / "diagnostics.csv").write_text(
            "step,time_s,n,kinetic_energy_j,max_overlap_ratio,force_ratio,adhesion_active\n"
            "5,0.5,3,1e-10,0,0.1,0\n10,1.0,3,1e-20,0,0.0001,1\n")
        for filename, zs in (("initial.csv", [3., 6., 9.]), ("particles.csv", [1., 3., 5.])):
            with (directory / filename).open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow("id,x,y,z,r,vx,vy,vz,wx,wy,wz".split(","))
                writer.writerows([i, 5, 5, z, 1, 0, 0, 0, 0, 0, 0] for i, z in enumerate(zs, 1))
        self.snapshot(directory, 5, [2., 4., 7.])
        return directory

    def snapshot(self, directory, step, zs, radii=(1., 1., 1.), orientations=None):
        magic = b'PEM3DSNP0001' if orientations is None else b'PEM3DSNP0002'
        header = magic+struct.pack("<iiqd", 0x01020304, 3, step, step*.1)
        positions = np.array([[5, 5, z] for z in zs], dtype="<f8")
        data = header+np.array([1, 2, 3], dtype="<i4").tobytes()+np.array(radii, dtype="<f8").tobytes()
        data += positions.tobytes()+np.zeros(18, dtype="<f8").tobytes()
        if orientations is not None:
            data += np.array(orientations, dtype='<f8').tobytes()
        (directory / "snapshots" / f"snapshot-{step:012d}.bin").write_bytes(data)

    def test_frames_include_real_initial_and_final_states(self):
        directory = self.setup_trajectory()
        trajectory = viewer.read_trajectory(directory)
        self.assertIsNone(trajectory.orientations)
        np.testing.assert_array_equal(trajectory.steps, [0, 5, 10])
        np.testing.assert_array_equal(trajectory.times, [0., .5, 1.])
        np.testing.assert_array_equal(trajectory.positions[:, :, 2], [[3, 6, 9], [2, 4, 7], [1, 3, 5]])
        self.assertEqual(trajectory.switch_time, .5)
        self.assertIn("OFF", viewer.phase(trajectory, .49))
        self.assertIn("ON", viewer.phase(trajectory, .5))
        self.assertEqual(viewer.phase(trajectory, 1.), "Converged")
        self.snapshot(directory, 10, [1., 3., 5.])
        self.assertEqual(len(viewer.read_trajectory(directory).times), 3)

    def test_changed_particle_radius_is_rejected(self):
        directory = self.setup_trajectory()
        self.snapshot(directory, 5, [2., 4., 7.], radii=(1., .9, 1.))
        with self.assertRaisesRegex(ValueError, "IDs and radii"):
            viewer.read_trajectory(directory)

    def test_vibration_and_geometry_stop_labels_preserve_spin_distinction(self):
        trajectory = viewer.read_trajectory(self.setup_trajectory())
        trajectory.config["vibration"] = {"start_time": .2, "frequency_hz": 10., "cycles": 2,
                                            "amplitude": [0., 0., 1e-6]}
        self.assertIn("Vibration", viewer.phase(trajectory, .3))
        trajectory.config["vibration"]["amplitude"] = [0., 0., 0.]
        self.assertIn("Waiting control", viewer.phase(trajectory, .3))
        trajectory.summary["status"] = "geometry_converged"
        self.assertIn("spin retained", viewer.phase(trajectory, 1.))
        trajectory.config["deposition"]["kinetic_scope"] = "translation"
        diagnostic = trajectory.diagnostics
        augmented = np.empty(len(diagnostic), dtype=diagnostic.dtype.descr+[("translational_kinetic_energy_j", "f8")])
        for name in diagnostic.dtype.names:
            augmented[name] = diagnostic[name]
        augmented["translational_kinetic_energy_j"] = 1e-25
        trajectory.diagnostics = augmented
        self.assertEqual(viewer.diagnostic_at(trajectory, .5)[0], 1e-25)
        trajectory.summary["status"] = "max_steps"
        self.assertEqual(viewer.phase(trajectory, 1.), "Step limit")

    def test_snapshot_after_final_time_is_rejected(self):
        directory = self.setup_trajectory()
        self.snapshot(directory, 11, [1., 3., 5.])
        with self.assertRaisesRegex(ValueError, "strictly increase"):
            viewer.read_trajectory(directory)

    def test_body_vectors_rotate_in_world_frame(self):
        q = [[np.sqrt(.5), 0, 0, np.sqrt(.5)], [.5, .5, .5, .5]]
        result = viewer.rotate_body_vectors(np.eye(3), q)
        np.testing.assert_allclose(result[0], [[0, 1, 0], [-1, 0, 0], [0, 0, 1]], atol=4e-16)
        np.testing.assert_allclose(result[1], [[0, 1, 0], [0, 0, 1], [1, 0, 0]], atol=4e-16)
        np.testing.assert_allclose(np.linalg.norm(result, axis=-1), 1, atol=4e-16)

    def test_orientation_frames_and_missing_or_conflicting_orientation(self):
        directory = self.setup_trajectory()
        q = np.array([[.5]*4, [0, 0, 1, 0], [1, 0, 0, 0]])
        self.snapshot(directory, 5, [2., 4., 7.], orientations=q)
        with self.assertRaisesRegex(ValueError, 'Mixed orientation'):
            viewer.read_trajectory(directory)
        for filename in ('initial.csv', 'particles.csv'):
            path = directory / filename
            with path.open(newline='') as stream:
                rows = list(csv.reader(stream))
            with path.open('w', newline='') as stream:
                writer = csv.writer(stream)
                writer.writerow(rows[0]+['qw', 'qx', 'qy', 'qz'])
                writer.writerows(row+list(quat) for row, quat in zip(rows[1:], q))
        trajectory = viewer.read_trajectory(directory)
        np.testing.assert_array_equal(trajectory.orientations, [q, q, q])
        self.snapshot(directory, 10, [1., 3., 5.], orientations=q)
        self.assertEqual(len(viewer.read_trajectory(directory).times), 3)
        self.snapshot(directory, 10, [1., 3., 5.], orientations=-q)
        with self.assertRaisesRegex(ValueError, 'orientation differs'):
            viewer.read_trajectory(directory)


if __name__ == "__main__":
    unittest.main()
