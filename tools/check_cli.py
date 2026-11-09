#!/usr/bin/env python3
"""Run the actual executable against isolated cases using only the standard library.

Usage: fpm run --runner 'python3 tools/check_cli.py'
"""

import csv
import math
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


if __name__ == "__main__":
    unittest.main(verbosity=2)
