#!/usr/bin/env python3
"""Run the actual executable against isolated cases using only the standard library.

Usage: fpm run --runner 'python3 tools/check_cli.py'
"""

import csv
import math
import json
import struct
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


EXECUTABLE = Path(sys.argv.pop(1)).resolve()
EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "free_fall.toml"
HEADER = ["id", "x", "y", "z", "r", "vx", "vy", "vz", "wx", "wy", "wz"]


class CommandLineTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="pem3d-test-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.case = self.root / "case with spaces"
        self.case.mkdir()
        self.work = self.root / "another working directory"
        self.work.mkdir()
        self.config = self.case / "input.toml"
        self.config.write_text(EXAMPLE.read_text())
        self.output = self.case / "particles.csv"

    def invoke(self, *arguments, success=True):
        result = subprocess.run(
            [str(EXECUTABLE), *map(str, arguments)],
            cwd=self.work,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
            timeout=15,
        )
        if success:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        return result

    def rows(self, path=None):
        with (path or self.output).open(newline="") as stream:
            reader = csv.DictReader(stream)
            self.assertEqual(reader.fieldnames, HEADER)
            return list(reader)

    def test_help_and_usage(self):
        self.assertIn("Usage:", self.invoke("--help").stdout)
        self.assertIn("Usage:", self.invoke(success=False).stderr)
        self.assertIn("Usage:", self.invoke(self.config, "extra", success=False).stderr)

    def test_missing_input(self):
        result = self.invoke(self.case / "missing.toml", success=False)
        self.assertIn("Cannot read", result.stderr)

    def test_free_fall_csv_and_repeatability(self):
        result = self.invoke(self.config)
        self.assertIn("Completed 1000 steps", result.stdout)
        rows = self.rows()
        self.assertEqual(len(rows), 2)
        self.assertFalse((self.work / "particles.csv").exists())
        positions = [[0.0, 0.0, 0.0005], [0.0001, 0.0, 0.0007]]
        velocities = [[0.0, 0.0, 0.0], [0.001, -0.002, 0.003]]
        spins = [[0.0, 0.0, 0.0], [1.0, 2.0, 3.0]]
        time = 0.01
        for index, row in enumerate(rows):
            self.assertEqual(int(row["id"]), index + 1)
            self.assertAlmostEqual(float(row["r"]), 35e-6, delta=1e-18)
            for axis, name in enumerate("xyz"):
                gravity = -1.62 if axis == 2 else 0.0
                expected_position = positions[index][axis] + velocities[index][axis] * time + gravity * time**2 / 2
                expected_velocity = velocities[index][axis] + gravity * time
                self.assertAlmostEqual(float(row[name]), expected_position, delta=1e-15)
                self.assertAlmostEqual(float(row["v" + name]), expected_velocity, delta=1e-13)
                self.assertEqual(float(row["w" + name]), spins[index][axis])
            self.assertTrue(all(math.isfinite(float(value)) for value in row.values()))
        first = self.output.read_bytes()
        self.invoke(self.config)
        self.assertEqual(self.output.read_bytes(), first)

    def test_zero_steps(self):
        self.config.write_text(self.config.read_text().replace("steps = 1000", "steps = 0"))
        self.invoke(self.config)
        row = self.rows()[1]
        self.assertAlmostEqual(float(row["z"]), 0.0007, delta=1e-18)
        self.assertAlmostEqual(float(row["vz"]), 0.003, delta=1e-18)

    def test_unsupported_physics_is_rejected(self):
        self.config.write_text(self.config.read_text() + '\n[contact]\nmodel = "hertz"\n')
        self.assertIn("contact", self.invoke(self.config, success=False).stderr)
        self.assertFalse(self.output.exists())

    def test_invalid_toml_is_rejected(self):
        self.config.write_text("[run\n")
        self.assertIn("Invalid TOML", self.invoke(self.config, success=False).stderr)
        self.assertFalse(self.output.exists())

    def test_output_error(self):
        self.config.write_text(self.config.read_text().replace('"particles.csv"', '"missing/particles.csv"'))
        self.assertIn("Cannot open output", self.invoke(self.config, success=False).stderr)

    def test_absolute_output(self):
        output = self.root / "absolute.csv"
        self.config.write_text(self.config.read_text().replace('"particles.csv"', '"' + str(output) + '"'))
        self.invoke(self.config)
        self.assertEqual(len(self.rows(output)), 2)
        self.assertFalse(self.output.exists())

    def test_elastic_collision(self):
        self.config.write_text((EXAMPLE.parent / "two_spheres.toml").read_text())
        self.invoke(self.config)
        rows = self.rows()
        self.assertAlmostEqual(float(rows[0]["vx"]), -0.01, delta=1e-5)
        self.assertAlmostEqual(float(rows[1]["vx"]), 0.01, delta=1e-5)
        with (self.case / "contacts.csv").open(newline="") as stream:
            self.assertEqual(list(csv.DictReader(stream)), [])

    def test_periodic_and_floor_contacts_csv(self):
        source = (EXAMPLE.parent / "periodic_floor.toml").read_text().replace("steps = 1000", "steps = 0")
        self.config.write_text(source)
        self.invoke(self.config)
        with (self.case / "contacts.csv").open(newline="") as stream:
            reader = csv.DictReader(stream)
            self.assertEqual(reader.fieldnames,
                             ["i", "j", "sx", "sy", "sz", "nx", "ny", "nz", "overlap", "fn", "ftx", "fty", "ftz"])
            rows = list(reader)
        self.assertEqual(len(rows), 3)
        pair = next(row for row in rows if int(row["j"]) > 0)
        self.assertEqual((int(pair["i"]), int(pair["j"]), int(pair["sx"])), (1, 2, -1))
        self.assertAlmostEqual(float(pair["overlap"]), 0.2e-6, delta=1e-18)
        self.assertEqual(sum(int(row["j"]) == 0 for row in rows), 2)
        self.assertTrue(all(float(row["fn"]) > 0 for row in rows))
        self.assertTrue(all(math.isfinite(float(value)) for row in rows for value in row.values()))

    def test_periodic_free_motion(self):
        self.config.write_text(self.config.read_text().replace(
            "[domain]\n", '[domain]\nlengths = [0.0003, 0.0003, 0]\nperiodic_axes = ["x", "y"]\n'))
        self.invoke(self.config)
        row = self.rows()[1]
        self.assertAlmostEqual(float(row["y"]), 0.00028, delta=1e-15)
        self.assertAlmostEqual(float(row["vy"]), -0.002, delta=1e-15)

    def test_periodic_floor_evolution(self):
        self.config.write_text((EXAMPLE.parent / "periodic_floor.toml").read_text())
        self.invoke(self.config)
        rows = self.rows()
        self.assertEqual(len(rows), 2)
        for row in rows:
            self.assertGreater(float(row["z"]), 0)
            for axis in "xy":
                self.assertGreaterEqual(float(row[axis]), 0)
                self.assertLess(float(row[axis]), 300e-6)
            self.assertTrue(all(math.isfinite(float(value)) for value in row.values()))

    def test_coincident_particles_fail(self):
        source = (EXAMPLE.parent / "two_spheres.toml").read_text().replace("[35e-6, 0, 0]", "[-35e-6, 0, 0]")
        self.config.write_text(source)
        self.assertIn("Coincident", self.invoke(self.config, success=False).stderr)
        self.assertFalse(self.output.exists())

    def test_adhesion_is_not_silently_ignored(self):
        self.config.write_text(self.config.read_text() + '\n[adhesion]\nmodel = "jkr"\n')
        self.assertIn("adhesion", self.invoke(self.config, success=False).stderr)
        self.assertFalse(self.output.exists())

    def test_checkpoint_preserves_contact_history(self):
        source = (EXAMPLE.parent / "periodic_floor.toml").read_text()
        source += '\n[rolling]\nfriction=0.1\n[adhesion]\npull_off_force=1.7e-7\n'
        source = source.replace('normal = "hertz"', 'normal = "hertz"\ntangential = "mdr"')
        self.config.write_text(source)
        self.invoke(self.config)
        expected_particles = self.output.read_bytes()
        expected_contacts = (self.case / "contacts.csv").read_bytes()
        self.config.write_text(source.replace("steps = 1000", "steps = 500") + '\n[checkpoint]\nfile="state.bin"\n')
        self.invoke(self.config)
        self.assertTrue((self.case / "state.bin").exists())
        self.assertFalse((self.case / "state.bin.tmp").exists())
        self.config.write_text(source + '\n[checkpoint]\nrestart="state.bin"\n')
        self.invoke(self.config)
        self.assertEqual(self.output.read_bytes(), expected_particles)
        self.assertEqual((self.case / "contacts.csv").read_bytes(), expected_contacts)
        self.config.write_text(source.replace("1.7e-7", "1.8e-7") + '\n[checkpoint]\nrestart="state.bin"\n')
        self.assertIn("checkpoint", self.invoke(self.config, success=False).stderr)
        data = bytearray((self.case / "state.bin").read_bytes())
        data[len(data)//2] ^= 1
        (self.case / "state.bin").write_bytes(data)
        self.config.write_text(source + '\n[checkpoint]\nrestart="state.bin"\n')
        self.assertIn("corrupt", self.invoke(self.config, success=False).stderr)

    def test_deposition_convergence_and_adhesion_switch(self):
        source = (EXAMPLE.parent / "lunar80.toml").read_text()
        source = source[:source.index("[checkpoint]")]
        source = source.replace("count = 80", "count = 1").replace("steps = 5000000", "steps = 20000")
        source = source.replace("height = 1e-4", "height = 1e-8")
        source = source.replace("check_interval = 1000", "check_interval = 50").replace("quiet_checks = 20", "quiet_checks = 5")
        source = source.replace("snapshot_interval = 100000", "snapshot_interval = 50")
        self.config.write_text(source)
        result = self.invoke(self.config)
        summary = json.loads((self.case / "summary.json").read_text())
        self.assertEqual(summary["status"], "converged", result.stdout)
        self.assertIn("Adhesion enabled", result.stdout)
        self.assertLess(summary["steps"], 20000)
        self.assertLessEqual(summary["max_overlap_ratio"], 1e-3)
        self.assertLessEqual(summary["kinetic_energy_j"], 1e-20)
        self.assertLessEqual(summary["force_ratio"], 1e-3)
        snapshot = sorted(self.case.glob("snapshot-*.bin"))[-1].read_bytes()
        self.assertEqual(snapshot[:12], b"PEM3DSNP0001")
        endian = "<" if snapshot[12:16] == b"\x04\x03\x02\x01" else ">"
        count, step, time = struct.unpack_from(endian+"iqd", snapshot, 16)
        self.assertEqual(count, 1)
        self.assertAlmostEqual(time, step*1e-7)
        self.assertEqual(len(snapshot), 120)

    def test_rain_seed_and_restart(self):
        source = (EXAMPLE.parent / "lunar80.toml").read_text()
        source = source[:source.index("[checkpoint]")]
        source = "\n".join(line for line in source.splitlines() if not line.startswith("pre_adhesion_"))+"\n"
        source = source.replace("count = 80", "count = 4").replace("steps = 5000000", "steps = 1000")
        source = source.replace('mode = "settle_then_adhere"', 'mode = "rain"\ninterval = 2e-5')
        source = source.replace('distribution = "fixed"', 'distribution = "uniform"\nradius_min=2e-5\nradius_max=6e-5')
        self.config.write_text(source)
        self.invoke(self.config)
        expected = self.output.read_bytes()
        self.assertEqual(len(self.rows()), 4)
        for row in self.rows():
            self.assertTrue(2e-5 <= float(row["r"]) <= 6e-5)
        self.config.write_text(source.replace("steps = 1000", "steps = 250")+'\n[checkpoint]\nfile="rain.bin"\n')
        self.invoke(self.config)
        self.config.write_text(source+'\n[checkpoint]\nrestart="rain.bin"\n')
        self.invoke(self.config)
        self.assertEqual(self.output.read_bytes(), expected)
        self.config.write_text(source.replace("seed = 42", "seed = 43"))
        self.invoke(self.config)
        self.assertNotEqual(self.output.read_bytes(), expected)

    def test_max_steps_is_not_convergence(self):
        source = (EXAMPLE.parent / "lunar80.toml").read_text().replace("steps = 5000000", "steps = 0")
        self.config.write_text(source)
        self.invoke(self.config)
        self.assertEqual(json.loads((self.case / "summary.json").read_text())["status"], "max_steps")

    def test_polydisperse_explicit_radii(self):
        source = self.config.read_text().replace("density = 3000.0", "density = 3000.0\nradii=[2e-5,6e-5]")
        self.config.write_text(source)
        self.invoke(self.config)
        self.assertEqual([float(row["r"]) for row in self.rows()], [2e-5, 6e-5])

    def test_truncated_lognormal_statistics_and_narrow_bounds(self):
        source = (EXAMPLE.parent / "lunar80.toml").read_text().split("[checkpoint]")[0]
        source = source.replace("steps = 5000000", "steps = 0").replace("count = 80", "count = 4096")
        lo, hi = 3.5e-5*math.exp(-0.4), 3.5e-5*math.exp(0.4)
        source = source.replace('distribution = "fixed"',
                                'distribution = "lognormal"\nradius_min=%.17g\nradius_max=%.17g\nlog_sigma=0.2' % (lo, hi))
        self.config.write_text(source)
        self.invoke(self.config)
        values = [float(row["r"]) for row in self.rows()]
        self.assertTrue(all(lo <= r <= hi for r in values))
        logs = [math.log(r/3.5e-5) for r in values]
        mean = sum(logs)/len(logs)
        sigma = math.sqrt(sum((x-mean)**2 for x in logs)/len(logs))
        self.assertLess(abs(mean), 0.01)
        self.assertTrue(0.16 < sigma < 0.19)  # sigma=0.2 normal truncated at +/-2 sigma
        source = source.replace("count = 4096", "count = 16").replace("log_sigma=0.2", "log_sigma=1e6")
        source = source.replace("radius_min=%.17g" % lo, "radius_min=3.4999999999e-5")
        source = source.replace("radius_max=%.17g" % hi, "radius_max=3.5000000001e-5")
        self.config.write_text(source)
        self.invoke(self.config)  # bounded rejection even for extremely narrow truncation
        self.assertEqual(len(self.rows()), 16)

    def test_invalid_deposition_and_cohesion_parameters(self):
        source = (EXAMPLE.parent / "lunar80.toml").read_text().replace("steps = 5000000", "steps = 0")
        replacements = [("count = 80", "count = 0"), ("seed = 42", "seed = 0"),
                        ('model = "epsd"', 'model = "unknown"'),
                        ('model = "epsd"', 'model = "constant"'),  # EPSD damping is irrelevant
                        ("pull_off_force = 1.7e-7", "pull_off_force = -1.0"),
                        ('model = "constant"', 'model = "jkr"'),  # JKR needs W, not Fc
                        ("quiet_checks = 20", "quiet_checks = 0"),
                        ('distribution = "fixed"', 'distribution = "lognormal"\nradius_min=2e-5\nradius_max=6e-5\nlog_sigma=-1.0')]
        for old, new in replacements:
            with self.subTest(new=new):
                self.config.write_text(source.replace(old, new))
                self.invoke(self.config, success=False)
                self.assertFalse(self.output.exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
