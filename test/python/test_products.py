# SPDX-License-Identifier: MPL-2.0
import csv
from pathlib import Path
import struct
import tempfile
import tomllib
import unittest

import numpy as np

from grain_dem.io import Packing, read_particles, read_contacts, read_snapshot, read_wheel, WHEEL_COLUMNS
from grain_dem.analysis import height_profile, overlap_metrics, coordination, vertical_exposure
from grain_dem.export import export_beach, dumps_toml


ROOT = Path(__file__).resolve().parents[2]


def packing(x, radii):
    return Packing(np.arange(1, len(radii)+1), x, radii, np.zeros((len(radii), 3)), np.zeros((len(radii), 3)))


class Products(unittest.TestCase):
    def test_clump_config_cannot_silently_export_spheres(self):
        p = packing([[2, 2, 1]], [1])
        for shapes in ({"shape_file": "particle.clump"}, {"shape_files": ["a.clump", "b.clump"]}):
            with self.assertRaisesRegex(ValueError, "shape-aware"):
                export_beach(p, {"particles": shapes})

    def test_exact_sphere_slice_volumes(self):
        p = packing([[2, 2, 1]], [1])
        profile = height_profile(p, [4, 4, 0], [0, 1, 2])
        np.testing.assert_allclose(profile["solid_fraction"], [np.pi/24, np.pi/24], rtol=1e-14)
        full = height_profile(p, [4, 4, 0], [-1, 3])
        self.assertAlmostEqual(float(full["solid_fraction"][0]), np.pi/48)

    def test_periodic_overlap_and_uniform_shrink(self):
        p = packing([[0.5001, 2, 0.9999], [4.5002, 2, 0.9999]], [1, 1])
        config = {"domain": {"lengths": [6, 6, 0], "periodic_axes": ["x", "y"], "floor_offset": 0}}
        maximum, scale = overlap_metrics(p, np.array([6, 6, 0]), np.array([True, True, False]), 0)
        self.assertAlmostEqual(maximum, 0.0001)
        self.assertAlmostEqual(scale, 0.9999)
        geometry, receipt = export_beach(p, config)
        radius = np.array([part["radius"] for part in geometry["mesh"]["parts"][1:]])
        shrink = packing(p.position, radius)
        maximum, _ = overlap_metrics(shrink, np.array([6, 6, 0]), np.array([True, True, False]), 0)
        self.assertEqual(maximum, 0)
        self.assertTrue(0.9998 < receipt["radius_scale"] < 1)
        self.assertEqual([x["beach_object_id"] for x in receipt["particles"]], [2, 3])

    def test_large_overlap_rejected(self):
        p = packing([[0, 0, 0.98]], [1])
        config = {"domain": {"lengths": [6, 6, 0], "periodic_axes": ["x", "y"]}}
        with self.assertRaisesRegex(ValueError, "settle"):
            export_beach(p, config)

    def test_v9_regolith3_round_trip(self):
        with (ROOT/"examples/beach-regolith3-template.toml").open("rb") as stream:
            template = tomllib.load(stream)
        spheres = [part for part in template["mesh"]["parts"] if part["kind"] == "sphere"]
        p = packing([part["center"] for part in spheres], [part["radius"] for part in spheres])
        floor = template["mesh"]["parts"][0]["center"][2]
        lengths = template["domain"]["box_max"][:2]+[0]
        config = {"domain": {"lengths": lengths, "periodic_axes": ["x", "y"], "floor_offset": floor}}
        # Go through GRAIN's public CSV reader as required by V9.
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"particles.csv"
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(["id", "x", "y", "z", "r", "vx", "vy", "vz", "wx", "wy", "wz"])
                writer.writerows([int(pid), *x, r, 0, 0, 0, 0, 0, 0] for pid, x, r in zip(p.ids, p.position, p.radius))
            case, receipt = export_beach(read_particles(path), config, template, overlap="keep")
        parsed = tomllib.loads(dumps_toml(case))
        for original, converted in zip(spheres, parsed["mesh"]["parts"][1:]):
            self.assertEqual(converted["center"], original["center"])
            self.assertEqual(converted["radius"], original["radius"])
        self.assertEqual(receipt["radius_scale"], 1)
        self.assertEqual(parsed["fields"]["boundary"], "periodic2")
        self.assertEqual(parsed["particles"]["species"][1]["distribution"]["temperature_ev"], 10)
        photo = parsed["particles"]["species"][2]["source"]
        self.assertEqual(photo["pos_high"], parsed["domain"]["box_max"])
        self.assertEqual(photo["pos_low"][2], parsed["domain"]["box_max"][2])
        template["run"]["restart"] = {"file": "old-geometry.bin"}
        with self.assertRaisesRegex(ValueError, "restart"):
            export_beach(p, config, template, overlap="keep")

    def test_coordination_excludes_floor_and_counts_pair_twice(self):
        p = packing([[0, 0, 1], [0, 0, 3], [0, 0, 5]], [1, 1, 1])
        contacts = {"i": [1, 1, 2], "j": [0, 2, 3], "sx": [0]*3, "sy": [0]*3, "sz": [0]*3}
        np.testing.assert_array_equal(coordination(p, contacts), [1, 2, 1])
        contacts["j"][2] = 7
        with self.assertRaises(ValueError):
            coordination(p, contacts)
        contacts["i"][2], contacts["j"][2] = 3, 2
        with self.assertRaises(ValueError):
            coordination(p, contacts)

    def test_vertical_exposure_handles_periodic_shadow(self):
        p = packing([[0.1, 2, 1], [6.1, 2, 3]], [1, 1])
        visibility = vertical_exposure(p, np.array([6, 6, 0]), np.array([True, True, False]))
        np.testing.assert_array_equal(visibility, [0, 1])

    def test_snapshot_both_endiannesses_and_truncation(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"snapshot.bin"
            for endian in ("<", ">"):
                data = b"PEM3DSNP0001"+struct.pack(endian+"iiqd", 0x01020304, 1, 12, 0.12)
                data += struct.pack(endian+"i10d", 3, 0.01, 1, 2, 3, 4, 5, 6, 7, 8, 9)
                path.write_bytes(data)
                p, step, time = read_snapshot(path)
                self.assertEqual(step, 12)
                self.assertEqual(time, 0.12)
                np.testing.assert_array_equal(p.position, [[1, 2, 3]])
                np.testing.assert_array_equal(p.velocity, [[4, 5, 6]])
                np.testing.assert_array_equal(p.omega, [[7, 8, 9]])
                self.assertIsNone(p.orientation)
                path.write_bytes(data[:-1])
                with self.assertRaises(ValueError):
                    read_snapshot(path)

    def test_snapshot_v2_orientations_and_corrupt_values(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'snapshot.bin'
            for endian in ('<', '>'):
                data = b'PEM3DSNP0002'+struct.pack(endian+'iiqd', 0x01020304, 2, 12, .12)
                data += struct.pack(endian+'2i20d', 1, 2, .01, .02, *range(18))
                quaternions = [[.5, .5, .5, .5], [0., 0., -1., 0.]]
                data += np.array(quaternions, dtype=endian+'f8').tobytes()
                path.write_bytes(data)
                p, step, time = read_snapshot(path)
                np.testing.assert_array_equal(p.orientation, quaternions)
                np.testing.assert_array_equal(p.position, [[0, 1, 2], [3, 4, 5]])
                self.assertEqual((step, time), (12, .12))
                for corrupt in (data[:-1], data+b'\0',
                                data[:-8]+struct.pack(endian+'d', float('nan')),
                                data[:-8]+struct.pack(endian+'d', 2.)):
                    path.write_bytes(corrupt)
                    with self.assertRaises(ValueError):
                        read_snapshot(path)

    def test_charge_columns_snapshot_v3_and_beach_receipt(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'particles.csv'
            header = 'id,x,y,z,r,vx,vy,vz,wx,wy,wz,qw,qx,qy,qz,charge_c,donor_sites,acceptor_sites'
            path.write_text(header+'\n1,1,2,1,1,0,0,0,0,0,0,1,0,0,0,-3e-15,10,20\n'
                            '2,4,2,1,1,0,0,0,0,0,0,1,0,0,0,3e-15,11,19\n')
            p = read_particles(path)
            np.testing.assert_array_equal(p.charge, [-3e-15, 3e-15])
            config = {"domain": {"lengths": [8, 8, 0], "periodic_axes": ["x", "y"], "floor_offset": 0}}
            _, receipt = export_beach(p, config)
            self.assertEqual([x["contact_charge_c"] for x in receipt["particles"]], [-3e-15, 3e-15])
            p.charge = None
            _, receipt = export_beach(p, config)
            self.assertNotIn("contact_charge_c", receipt["particles"][0])
            snapshot = Path(directory)/'snapshot.bin'
            for endian, marker in (('<', b'\x04\x03\x02\x01'), ('>', b'\x01\x02\x03\x04')):
                body = struct.pack(endian+'2i20d', 1, 2, .01, .02, *range(18))
                body += struct.pack(endian+'8d', 1, 0, 0, 0, 0, 1, 0, 0)+struct.pack(endian+'2d', -2e-15, 5e-16)
                snapshot.write_bytes(b'PEM3DSNP0003'+marker+struct.pack(endian+'iqd', 2, 7, 0.5)+body)
                p, step, time = read_snapshot(snapshot)
                self.assertEqual((step, time), (7, 0.5))
                np.testing.assert_array_equal(p.charge, [-2e-15, 5e-16])
                np.testing.assert_array_equal(p.orientation, [[1, 0, 0, 0], [0, 1, 0, 0]])
                snapshot.write_bytes(snapshot.read_bytes()[:-8])
                with self.assertRaisesRegex(ValueError, "truncated"):
                    read_snapshot(snapshot)
        with self.assertRaisesRegex(ValueError, "charge"):
            Packing([1], [[0, 0, 0]], [1], [[0, 0, 0]], [[0, 0, 0]], charge=[np.nan])

    def test_csv_orientation_and_legacy_products(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'particles.csv'
            header = 'id,x,y,z,r,vx,vy,vz,wx,wy,wz'
            row = '1,0,0,1,1,0,0,0,0,0,1'
            path.write_text(header+'\n'+row+'\n')
            self.assertIsNone(read_particles(path).orientation)
            path.write_text(header+',qw,qx,qy,qz\n'+row+',0.5,0.5,0.5,0.5\n')
            np.testing.assert_array_equal(read_particles(path).orientation, [[.5]*4])
            path.write_text(header+',qw\n'+row+',1\n')
            with self.assertRaisesRegex(ValueError, 'Missing quaternion'):
                read_particles(path)
            for q in ('0,0,0,0', '1,1,0,0', 'nan,0,0,0'):
                path.write_text(header+',qw,qx,qy,qz\n'+row+','+q+'\n')
                with self.assertRaisesRegex(ValueError, 'unit quaternions'):
                    read_particles(path)

    def test_empty_contact_csv(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"contacts.csv"
            path.write_text("i,j,sx,sy,sz,nx,ny,nz,overlap,fn,ftx,fty,ftz\n")
            self.assertEqual(len(read_contacts(path)["i"]), 0)

    def test_wheel_csv_and_wall_contacts(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"wheel.csv"
            row = ["100", "1e-4"] + ["0.5"]*20 + ["3", "1e-3", "2e-5"]
            path.write_text(",".join(WHEEL_COLUMNS) + "\n" + ",".join(row) + "\n")
            wheel = read_wheel(path)
            self.assertEqual(wheel["step"].tolist(), [100])
            self.assertEqual(wheel["contacts"].dtype.kind, "i")
            self.assertEqual(wheel["travel_m"].tolist(), [2e-5])
            path.write_text(",".join(WHEEL_COLUMNS[:-1]) + "\n")
            with self.assertRaises(ValueError):
                read_wheel(path)
        # Wheel parts (j < 0) are walls: like the floor, they add no coordination.
        contacts = {"i": np.array([1, 1, 1, 2]), "j": np.array([2, 0, -1, -3]), "sx": np.zeros(4, int),
                    "sy": np.zeros(4, int), "sz": np.zeros(4, int)}
        self.assertEqual(coordination(packing([[0, 0, 1], [1, 0, 1]], [1, 2]), contacts).tolist(), [1, 1])

    def test_invalid_particle_ids_and_finite_values(self):
        with self.assertRaises(ValueError):
            packing([[0, 0, float("nan")]], [1])
        with self.assertRaises(ValueError):
            Packing([1, 1], np.zeros((2, 3)), [1, 1], np.zeros((2, 3)), np.zeros((2, 3)))
        for ids in ([1.5], [True], [2**64-1], 1):
            with self.subTest(ids=ids), self.assertRaises(ValueError):
                Packing(ids, np.zeros((1, 3)), [1], np.zeros((1, 3)), np.zeros((1, 3)))


if __name__ == "__main__":
    unittest.main()
