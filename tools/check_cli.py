#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Run the actual executable against isolated cases using only the standard library.

Usage: fpm run --runner 'python3 tools/check_cli.py'
"""

import csv
import math
import json
import os
import struct
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import zlib


EXECUTABLE = Path(sys.argv.pop(1)).resolve()
EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "free_fall.toml"
HEADER = ["id", "x", "y", "z", "r", "vx", "vy", "vz", "wx", "wy", "wz", "qw", "qx", "qy", "qz"]


WHEEL_COLUMNS = ["step", "time_s", "x_m", "y_m", "z_m", "vx_m_s", "vz_m_s", "angle_rad", "omega_rad_s", "slip",
                 "fx_n", "fy_n", "fz_n", "torque_x_n_m", "torque_y_n_m", "torque_z_n_m", "fx_mean_n", "fy_mean_n",
                 "fz_mean_n", "torque_x_mean_n_m", "torque_y_mean_n_m", "torque_z_mean_n_m", "contacts",
                 "rim_bottom_z_m", "travel_m"]


def wheel_bed(steps, wheel=True, extra_wheel="", checkpoint=""):
    """Two lattice layers (96 spheres, r = 100 um) under a 1 mm wheel with six grousers."""
    radius, layer = 1e-4, 2**0.5 * 1e-4
    positions = []
    for z, offset in ((radius, 0.0), (radius + layer, radius)):
        for j in range(3):
            for i in range(16):
                positions.append(f"[{(2*i+1)*radius + offset:.12e}, {(2*j+1)*radius + offset:.12e}, {z:.12e}]")
    text = f"""[run]
dt = 1e-6
steps = {steps}
[domain]
lengths = [3.2e-3, 6e-4, 0]
periodic_axes = ["x", "y"]
floor_offset = 0.0
[particles]
radius = 1e-4
density = 3000
positions = [{", ".join(positions)}]
[material]
young_modulus = 1e7
[contact]
normal = "hertz"
restitution = 0.5
friction = 0.5
[rolling]
friction = 0.1
[output]
particles_file = "particles.csv"
contacts_file = "contacts.csv"
summary_file = "summary.json"
diagnostics_file = "diagnostics.csv"
"""
    if wheel:
        text += 'wheel_file = "wheel.csv"\nwheel_interval = 100\n'
        text += f"""[wheel]
radius = 1e-3
center = [1.0e-3, 3e-4, {radius + layer + radius + 1e-3 + 5e-6:.12e}]
speed = 0.1
slip = 0.2
start_time = 5e-4
ramp_time = 5e-4
vertical = "load"
load = 2e-6
mass = 2e-7
grousers = 6
grouser_height = 1e-4
grouser_thickness = 5e-5
{extra_wheel}"""
    return text + checkpoint


class CommandLineTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="grain-test-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.case = self.root / "case with spaces"
        self.case.mkdir()
        self.work = self.root / "another working directory"
        self.work.mkdir()
        self.config = self.case / "input.toml"
        self.config.write_text(EXAMPLE.read_text())
        self.output = self.case / "particles.csv"

    def invoke(self, *arguments, success=True, env=None):
        result = subprocess.run(
            [str(EXECUTABLE), *map(str, arguments)],
            cwd=self.work,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
            timeout=15,
            env=env,
        )
        if success:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        return result

    def test_openmp_reproduces_contacts_and_charging(self):
        spacing = 1.999e-4
        positions = "\n".join(f"[{(i+.5)*spacing}, {(j+.5)*spacing}, {(k+.5)*spacing}],"
                              for k in range(16) for j in range(12) for i in range(12))
        length = 12 * spacing
        self.config.write_text(f'''[run]
dt = 1e-8
steps = 3
[domain]
gravity = [0.0, 0.0, 0.0]
lengths = [{length}, {length}, 0.0]
periodic_axes = ["x", "y"]
floor_offset = 0.0
[particles]
radius = 1e-4
density = 3000.0
positions = [
{positions}
]
[material]
young_modulus = 1e8
poisson_ratio = 0.25
[contact]
normal = "hertz"
tangential = "mdr"
restitution = 0.5
friction = 0.5
[tribocharging]
model = "donor_acceptor"
site_length = 1e-9
patch_length = 7e-8
donor_fraction = 0.2
acceptor_fraction = 0.6
transfer_probability = 0.1
coulomb_force = true
[output]
particles_file = "particles.csv"
contacts_file = "contacts.csv"
summary_file = "summary.json"
[checkpoint]
file = "state.bin"
''')
        files = ("particles.csv", "contacts.csv", "summary.json", "state.bin")
        env = {**os.environ, "OMP_DYNAMIC": "FALSE", "OMP_THREAD_LIMIT": "4"}
        self.invoke(self.config, env={**env, "OMP_NUM_THREADS": "1"})
        expected = {name: (self.case / name).read_bytes() for name in files}
        with self.output.open(newline="") as stream:
            self.assertTrue(any(float(row["charge_c"]) != 0.0 for row in csv.DictReader(stream)))
        for threads in (2, 4):
            self.invoke(self.config, env={**env, "OMP_NUM_THREADS": str(threads)})
            for name in files:
                self.assertEqual((self.case / name).read_bytes(), expected[name], (threads, name))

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
            spin = math.sqrt(sum(w*w for w in spins[index]))
            expected_q = ([math.cos(spin*time/2)] + [math.sin(spin*time/2)*w/spin for w in spins[index]]
                          if spin else [1., 0., 0., 0.])
            for key, expected in zip(("qw", "qx", "qy", "qz"), expected_q):
                self.assertAlmostEqual(float(row[key]), expected, delta=2e-14)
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
        source = source.replace('[material]', 'orientations=[[0.5,0.5,0.5,0.5],[0,0,1,0]]\n'
                                             'angular_velocities=[[1,2,3],[-3,-2,-1]]\n[material]')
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

    def test_auto_resume_continues_own_checkpoint(self):
        # A requeued job reruns its unchanged input in the same directory.
        source = (EXAMPLE.parent / "periodic_floor.toml").read_text().replace("steps = 1000", "steps = 4000")
        source = source.replace('[material]', 'orientations=[[0.5,0.5,0.5,0.5],[0,0,1,0]]\n'
                                             'angular_velocities=[[1,2,3],[-3,-2,-1]]\n[material]')
        source += '\n[rolling]\nfriction=0.1\n[adhesion]\npull_off_force=1.7e-7\n'
        source = source.replace('normal = "hertz"', 'normal = "hertz"\ntangential = "mdr"')
        source = source.replace('contacts_file = "contacts.csv"', 'contacts_file = "contacts.csv"\n'
                                'summary_file = "summary.json"\ndiagnostics_file = "diagnostics.csv"\n'
                                'snapshot_prefix = "snapshot-"\nsnapshot_interval = 1000')
        source += '\n[checkpoint]\nfile = "checkpoint.bin"\ninterval = 1000\n'
        auto = source + 'resume = "auto"\n'
        names = ["particles.csv", "contacts.csv", "summary.json", "checkpoint.bin",
                 *("snapshot-%012d.bin" % step for step in (2000, 3000, 4000))]

        def run(name, text, success=True):
            directory = self.root / name
            directory.mkdir(exist_ok=True)
            (directory / "input.toml").write_text(text)
            return directory, self.invoke(directory / "input.toml", success=success)

        def assert_outputs(directory, diagnostics):
            for name in names:
                self.assertEqual((directory / name).read_bytes(), expected[name], name)
            self.assertEqual((directory / "diagnostics.csv").read_text(), diagnostics)

        # The default "off" runs from step 0 as before; "auto" without a checkpoint does the same.
        reference, _ = run("reference", source)
        expected = {name: (reference / name).read_bytes() for name in names}
        rows = (reference / "diagnostics.csv").read_text().splitlines(keepends=True)
        self.assertEqual([int(row.split(",")[0]) for row in rows[1:]], [1000, 2000, 3000, 4000])
        fresh, result = run("fresh", auto)
        self.assertNotIn("Resuming", result.stdout)
        assert_outputs(fresh, "".join(rows))

        # A continuation of a parent run stopped after its checkpoint at step 2000, leaving
        # a row past the checkpoint, a row cut short and a half-written checkpoint.
        run("parent", source.replace("steps = 4000", "steps = 1000"))
        continued = auto + 'restart = "../parent/checkpoint.bin"\n'
        child, result = run("child", continued.replace("steps = 4000", "steps = 2000"))
        self.assertNotIn("Resuming", result.stdout)
        self.assertGreater(len((child / "contacts.csv").read_text().splitlines()), 1, "stop during contact")
        with (child / "diagnostics.csv").open("a") as stream:
            stream.write(rows[3] + rows[4][:40])
        (child / "checkpoint.bin.tmp").write_bytes(b"partial")
        (child / "snapshot-000000003000.bin").write_bytes(b"partial")
        for name in ("particles.csv", "contacts.csv", "summary.json"):
            (child / name).unlink()

        # The rerun continues from its own checkpoint, not the parent's, and ends as one run would.
        # Its diagnostics start after the parent's step, as with an explicit restart.
        _, result = run("child", continued)
        self.assertIn("Resuming from", result.stdout)
        self.assertIn("at step 2000", result.stdout)
        assert_outputs(child, rows[0] + "".join(rows[2:]))
        _, result = run("child", continued)
        self.assertIn("at step 4000", result.stdout)
        assert_outputs(child, rows[0] + "".join(rows[2:]))

        # An own checkpoint that does not fit the input stops the run and stays unchanged.
        state = (child / "checkpoint.bin").read_bytes()
        _, result = run("child", continued.replace("1.7e-7", "1.8e-7"), success=False)
        self.assertIn('checkpoint.resume = "auto"', result.stderr)
        self.assertIn("settings differ", result.stderr)
        self.assertEqual((child / "checkpoint.bin").read_bytes(), state)
        corrupt = bytearray(state)
        corrupt[len(corrupt)//2] ^= 1
        (child / "checkpoint.bin").write_bytes(corrupt)
        _, result = run("child", continued, success=False)
        self.assertIn("corrupt", result.stderr)
        self.assertEqual((child / "checkpoint.bin").read_bytes(), corrupt)

        # "off" ignores the run's own checkpoint and restarts from checkpoint.restart as before.
        _, result = run("child", continued.replace('resume = "auto"', 'resume = "off"'))
        self.assertNotIn("Resuming", result.stdout)
        assert_outputs(child, rows[0] + "".join(rows[2:]))

    def wheel_rows(self, path):
        with path.open(newline="") as stream:
            reader = csv.DictReader(stream)
            self.assertEqual(reader.fieldnames, WHEEL_COLUMNS)
            return list(reader)

    def test_wheel_outputs_restart_and_resume(self):
        def run(name, text, success=True):
            directory = self.root / name
            directory.mkdir(exist_ok=True)
            (directory / "input.toml").write_text(text)
            return directory, self.invoke(directory / "input.toml", success=success)

        reference, _ = run("reference", wheel_bed(3000))
        rows = self.wheel_rows(reference / "wheel.csv")
        self.assertEqual([int(row["step"]) for row in rows], list(range(0, 3001, 100)))
        self.assertEqual(float(rows[0]["vx_m_s"]), 0.0)
        last = rows[-1]
        self.assertAlmostEqual(float(last["vx_m_s"]), 0.1, delta=1e-15)
        self.assertAlmostEqual(float(last["omega_rad_s"]), 0.1/(1e-3*0.8), delta=1e-9)
        self.assertAlmostEqual(float(last["slip"]), 0.2, delta=1e-12)
        # Exact drive integral: 0.25 ms of ramp at half speed and 2 ms at full speed.
        self.assertAlmostEqual(float(last["travel_m"]), 0.1*2.25e-3, delta=1e-15)
        self.assertGreater(int(last["contacts"]), 0)
        self.assertGreater(float(last["fz_mean_n"]), 0.0)
        summary = json.loads((reference / "summary.json").read_text())
        self.assertEqual(summary["status"], "completed")
        self.assertEqual(summary["wheel_contacts"], int(last["contacts"]))
        self.assertAlmostEqual(summary["wheel_fz_n"], float(last["fz_n"]), delta=1e-20)
        with (reference / "contacts.csv").open(newline="") as stream:
            parts = {int(row["j"]) for row in csv.DictReader(stream) if int(row["j"]) < 0}
        self.assertTrue(parts and parts <= set(range(-7, 0)), parts)

        # A continuation from a checkpoint reproduces the trajectory and the wheel rows.
        run("part", wheel_bed(1550, checkpoint='[checkpoint]\nfile = "state.bin"\n'))
        continued, _ = run("continued", wheel_bed(3000, checkpoint='[checkpoint]\nrestart = "../part/state.bin"\n'))
        for name in ("particles.csv", "contacts.csv", "summary.json"):
            self.assertEqual((continued / name).read_bytes(), (reference / name).read_bytes(), name)
        lines = (reference / "wheel.csv").read_text().splitlines(keepends=True)
        self.assertEqual((continued / "wheel.csv").read_text(), lines[0] + "".join(lines[17:]))

        # An automatic resume keeps the rows up to the checkpoint and ends as one run would.
        # The first run stops at step 1550 after writing a later row and part of another.
        auto = '[checkpoint]\nfile = "state.bin"\ninterval = 700\nresume = "auto"\n'
        resumed, _ = run("resumed", wheel_bed(1550, checkpoint=auto))
        with (resumed / "wheel.csv").open("a") as stream:
            stream.write(lines[17] + lines[18][:30])
        _, result = run("resumed", wheel_bed(3000, checkpoint=auto))
        self.assertIn("at step 1550", result.stdout)
        for name in ("particles.csv", "contacts.csv", "summary.json", "wheel.csv"):
            self.assertEqual((resumed / name).read_bytes(), (reference / name).read_bytes(), name)

        # The wheel settings bind its checkpoint; a run without [wheel] cannot continue it.
        changed = wheel_bed(3000, extra_wheel="friction = 0.4\n", checkpoint='[checkpoint]\nrestart = "../part/state.bin"\n')
        _, result = run("changed", changed, success=False)
        self.assertIn("[wheel] settings differ", result.stderr)
        bare = wheel_bed(3000, wheel=False, checkpoint='[checkpoint]\nrestart = "../part/state.bin"\n')
        _, result = run("bare", bare, success=False)
        self.assertIn("contains a wheel", result.stderr)

    def test_wheel_on_a_bed_checkpoint(self):
        bed = self.root / "bed"
        bed.mkdir()
        (bed / "input.toml").write_text(wheel_bed(400, wheel=False, checkpoint='[checkpoint]\nfile = "bed.bin"\n'))
        self.invoke(bed / "input.toml")
        wheel = self.root / "wheel"
        wheel.mkdir()
        (wheel / "input.toml").write_text(wheel_bed(1000, checkpoint='[checkpoint]\nrestart = "../bed/bed.bin"\n'))
        self.invoke(wheel / "input.toml")
        rows = self.wheel_rows(wheel / "wheel.csv")
        # The wheel is placed at the restart step and its clock starts there.
        self.assertEqual([int(row["step"]) for row in rows], [400, 500, 600, 700, 800, 900, 1000])
        self.assertEqual(float(rows[0]["travel_m"]), 0.0)
        # 0.6 ms after placement: 0.1 ms into the 0.5 ms ramp.
        self.assertAlmostEqual(float(rows[-1]["travel_m"]), 0.1*0.5*(0.1e-3)**2/0.5e-3, delta=1e-15)

    def test_finite_wheel_without_y_period(self):
        def bed(steps, checkpoint=""):
            return wheel_bed(steps, extra_wheel="width = 4e-4\n", checkpoint=checkpoint).replace(
                'periodic_axes = ["x", "y"]', 'periodic_axes = ["x"]')

        def run(name, text):
            directory = self.root / name
            directory.mkdir()
            (directory / "input.toml").write_text(text)
            self.invoke(directory / "input.toml")
            return directory

        reference = run("reference", bed(2000))
        rows = self.wheel_rows(reference / "wheel.csv")
        self.assertGreater(int(rows[-1]["contacts"]), 0)
        self.assertGreater(float(rows[-1]["fz_mean_n"]), 0.0)
        run("part", bed(900, '[checkpoint]\nfile = "state.bin"\n'))
        continued = run("continued", bed(2000, '[checkpoint]\nrestart = "../part/state.bin"\n'))
        for name in ("particles.csv", "contacts.csv", "summary.json"):
            self.assertEqual((continued / name).read_bytes(), (reference / name).read_bytes(), name)
        lines = (reference / "wheel.csv").read_text().splitlines(keepends=True)
        self.assertEqual((continued / "wheel.csv").read_text(), lines[0] + "".join(lines[11:]))

    def test_large_explicit_input_restarts(self):
        # Over 2000 explicit rows, the restart signature hashes the arrays instead of their text.
        spacing = 2.001e-4
        centers = [((i+.5)*spacing, (j+.5)*spacing, 1e-4+k*spacing)
                   for k in range(16) for j in range(12) for i in range(12)]

        def source(steps, moved=None, checkpoint="", points=centers):
            positions = [f"[{x + (1e-9 if n == moved else 0.0)}, {y}, {z}]" for n, (x, y, z) in enumerate(points)]
            return f"""[run]
dt = 1e-7
steps = {steps}
[domain]
lengths = [{12*spacing}, {12*spacing}, 0]
periodic_axes = ["x", "y"]
floor_offset = 0.0
[particles]
radius = 1e-4
density = 3000
positions = [{", ".join(positions)}]
[material]
young_modulus = 1e8
[contact]
normal = "hertz"
restitution = 0.5
friction = 0.5
[output]
particles_file = "particles.csv"
{checkpoint}"""

        self.config.write_text(source(4))
        self.invoke(self.config)
        expected = self.output.read_bytes()
        self.config.write_text(source(2, checkpoint='[checkpoint]\nfile = "state.bin"\n'))
        self.invoke(self.config)
        self.config.write_text(source(4, checkpoint='[checkpoint]\nrestart = "state.bin"\n'))
        self.invoke(self.config)
        self.assertEqual(self.output.read_bytes(), expected)
        self.config.write_text(source(4, moved=1000, checkpoint='[checkpoint]\nrestart = "state.bin"\n'))
        self.assertIn("settings differ", self.invoke(self.config, success=False).stderr)

        # Recreate a v0.5.1 signature with toml-f's own number formatting.
        # Each half is below the digest threshold and stores the complete array.
        def half(points):
            self.config.write_text(source(0, points=points, checkpoint='[checkpoint]\nfile = "half.bin"\n'))
            self.invoke(self.config)
            data = (self.case / "half.bin").read_bytes()
            size, = struct.unpack_from("=i", data, 12)
            signature = data[16:16+size]
            line = next(s for s in signature.splitlines() if s.startswith(b"positions = ["))
            return signature, line

        mid = len(centers) // 2
        signature, left = half(centers[:mid])
        _, right = half(centers[mid:])
        joined = left[:left.rindex(b"]")].rstrip() + b", " + right.split(b"[", 1)[1].lstrip()
        legacy = signature.replace(left, joined)
        state = self.case / "state.bin"
        compact = state.read_bytes()
        size, = struct.unpack_from("=i", compact, 12)
        old = compact[:12] + struct.pack("=i", len(legacy)) + legacy + compact[16+size:-8]
        old += struct.pack("=q", zlib.adler32(old))
        state.write_bytes(old)
        resume = '[checkpoint]\nfile = "state.bin"\nresume = "auto"\n'
        self.config.write_text(source(4, moved=1000, checkpoint=resume))
        self.invoke(self.config, success=False)
        self.assertEqual(state.read_bytes(), old)
        self.config.write_text(source(4, checkpoint=resume))
        self.invoke(self.config)
        self.assertEqual(self.output.read_bytes(), expected)
        self.assertEqual(state.read_bytes()[:16+size], compact[:16+size])

    def test_wheel_rejections(self):
        cases = [
            ("speed = 0.1", "speed = -0.1", "wheel.speed"),
            ("slip = 0.2", "slip = 0.2\nangular_velocity = 100", "exactly one"),
            ('periodic_axes = ["x", "y"]', 'periodic_axes = ["x"]', "periodic y"),
            ("lengths = [3.2e-3, 6e-4, 0]", "lengths = [2.5e-3, 6e-4, 0]", "unique wheel image"),
            ("mass = 2e-7", "", "wheel.mass"),
            ("[rolling]", "[vibration]\namplitude = [0, 0, 1e-6]\nfrequency_hz = 100\n[rolling]", "[vibration]"),
        ]
        for old, new, message in cases:
            with self.subTest(message=message):
                self.config.write_text(wheel_bed(10).replace(old, new))
                self.assertIn(message, self.invoke(self.config, success=False).stderr)
                self.assertFalse(self.output.exists())
        # Spheres inside the wheel stop the run like spheres behind the floor.
        self.config.write_text(wheel_bed(10).replace("center = [1.0e-3, 3e-4,", "center = [1.0e-3, 3e-4, 1.15e-3] #"))
        self.assertIn("inside the wheel", self.invoke(self.config, success=False).stderr)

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
        self.assertEqual(snapshot[:12], b"PEM3DSNP0002")
        endian = "<" if snapshot[12:16] == b"\x04\x03\x02\x01" else ">"
        count, step, time = struct.unpack_from(endian+"iqd", snapshot, 16)
        self.assertEqual(count, 1)
        self.assertAlmostEqual(time, step*1e-7)
        self.assertEqual(len(snapshot), 152)

    def test_geometry_convergence_retains_unconstrained_spin(self):
        source = (EXAMPLE.parent / 'lunar80.toml').read_text().split('[checkpoint]')[0]
        source = source.replace('count = 80', 'count = 1').replace('steps = 5000000', 'steps = 40000')
        source = source.replace('height = 1e-4', 'height = 1e-8')
        source = source.replace('check_interval = 1000', 'check_interval = 50').replace('quiet_checks = 20', 'quiet_checks = 5')
        for scope, status in [('total', 'max_steps'), ('translation', 'geometry_converged')]:
            with self.subTest(scope=scope):
                case = source.replace('[deposition]', f'[deposition]\nkinetic_scope="{scope}"')
                self.config.write_text(case.replace('steps = 40000', 'steps = 0') +
                                       '\n[checkpoint]\nfile="spin.bin"\n')
                self.invoke(self.config)
                # Seed a physical, free spin about the horizontal floor's normal.
                # Locate the unique position vector so this fixture is independent
                # of the compiler's derived-type storage layout.
                data = bytearray((self.case/'spin.bin').read_bytes())
                position = struct.pack('=3d', *(float(self.rows()[0][k]) for k in ('x','y','z')))
                self.assertEqual(data.count(position), 1)
                offset = data.index(position)+48  # position[3], velocity[3], omega[3]
                self.assertEqual(data[offset:offset+24], struct.pack('=3d',0.,0.,0.))
                data[offset:offset+24] = struct.pack('=3d',0.,0.,10.)
                data[-8:] = struct.pack('=q', zlib.adler32(data[:-8]))
                (self.case/'spin.bin').write_bytes(data)
                self.config.write_text(case+'\n[checkpoint]\nrestart="spin.bin"\n')
                self.invoke(self.config)
                summary = json.loads((self.case/'summary.json').read_text())
                self.assertEqual(summary['status'],status)
                self.assertEqual(summary['kinetic_scope'],scope)
                self.assertGreater(summary['rotational_kinetic_energy_j'],1e-20)
                self.assertAlmostEqual(float(self.rows()[0]['wz']),10.,delta=1e-12)
                if scope == 'translation':
                    self.assertLessEqual(summary['translational_kinetic_energy_j'],1e-20)
                    self.assertLessEqual(summary['force_ratio'],1e-3)
        self.config.write_text(source.replace('[deposition]','[deposition]\nkinetic_scope="invalid"'))
        self.assertIn('kinetic_scope',self.invoke(self.config,success=False).stderr)

    def test_vibration_restart_during_ramp(self):
        source = EXAMPLE.read_text() + ('\n[vibration]\namplitude=[1e-7,0,3e-7]\n'
            'frequency_hz=500\nstart_time=0.002\ncycles=2\nramp_cycles=1\n')
        self.config.write_text(source)
        self.invoke(self.config)
        expected = self.output.read_bytes()
        self.config.write_text(source.replace('steps = 1000', 'steps = 350') +
                               '\n[checkpoint]\nfile="vibration.bin"\n')
        self.invoke(self.config)
        self.config.write_text(source + '\n[checkpoint]\nrestart="vibration.bin"\n')
        self.invoke(self.config)
        self.assertEqual(self.output.read_bytes(), expected)
        self.config.write_text(source.replace('frequency_hz=500', 'frequency_hz=400') +
                               '\n[checkpoint]\nrestart="vibration.bin"\n')
        self.assertIn('checkpoint', self.invoke(self.config, success=False).stderr)

    def test_zero_amplitude_control_delays_adhesion_and_convergence(self):
        source = (EXAMPLE.parent / 'lunar80.toml').read_text().split('[checkpoint]')[0]
        source = source.replace('count = 80', 'count = 1').replace('steps = 5000000', 'steps = 40000')
        source = source.replace('height = 1e-4', 'height = 1e-8')
        source = source.replace('check_interval = 1000', 'check_interval = 50').replace('quiet_checks = 20', 'quiet_checks = 5')
        source += ('\n[vibration]\namplitude=[0,0,0]\nfrequency_hz=2000\n'
                   'start_time=0.001\ncycles=2\nramp_cycles=1\n')
        self.config.write_text(source)
        self.invoke(self.config)
        summary = json.loads((self.case / 'summary.json').read_text())
        self.assertEqual(summary['status'], 'converged')
        self.assertGreater(summary['steps'], 20000)
        with (self.case / 'diagnostics.csv').open() as stream:
            diagnostic = list(csv.DictReader(stream))
        self.assertTrue(all(int(row['adhesion_active']) == 0 for row in diagnostic if float(row['time_s']) < 0.002))
        self.assertTrue(all(float(row['box_az_m_s2']) == 0 for row in diagnostic))

    def test_initial_orientation_and_snapshot_csv_agree(self):
        source = EXAMPLE.read_text().replace('[output]',
            'orientations=[[0,1,0,0],[0.5,0.5,0.5,0.5]]\n[output]\n'
            'snapshot_prefix="snapshot-"\nsnapshot_interval=1000')
        self.config.write_text(source.replace('steps = 1000', 'steps = 0'))
        self.invoke(self.config)
        self.assertEqual([float(self.rows()[1][k]) for k in HEADER[-4:]], [0.5]*4)
        self.config.write_text(source)
        self.invoke(self.config)
        snapshot = (self.case / 'snapshot-000000001000.bin').read_bytes()
        self.assertEqual(snapshot[:12], b'PEM3DSNP0002')
        endian = '<' if snapshot[12:16] == b'\x04\x03\x02\x01' else '>'
        self.assertEqual(len(snapshot), 36+116*2)
        quaternion = struct.unpack_from(endian+'8d', snapshot, 36+84*2)
        for i, row in enumerate(self.rows()):
            self.assertEqual([float(row[k]) for k in HEADER[-4:]], list(quaternion[4*i:4*i+4]))

    def test_legacy_checkpoint_reports_missing_orientation(self):
        source = EXAMPLE.read_text()+'\n[checkpoint]\nfile="state.bin"\n'
        self.config.write_text(source)
        self.invoke(self.config)
        path = self.case / 'state.bin'
        data = bytearray(path.read_bytes())
        self.assertEqual(data[:12], b'PEM3DCK0004 ')
        data[:12] = b'PEM3DCK0003 '
        data[-8:] = struct.pack('=q', zlib.adler32(data[:-8]))
        path.write_bytes(data)
        self.config.write_text(source.replace('file="state.bin"', 'restart="state.bin"'))
        self.assertIn('no particle orientations', self.invoke(self.config, success=False).stderr)

    def test_checkpoint_rejects_invalid_orientation_even_with_valid_checksum(self):
        source = EXAMPLE.read_text()+'\n[checkpoint]\nfile="state.bin"\n'
        self.config.write_text(source)
        self.invoke(self.config)
        path = self.case / 'state.bin'
        data = bytearray(path.read_bytes())
        q = [float(self.rows()[1][k]) for k in HEADER[-4:]]
        packed = struct.pack('=4d', *q)
        self.assertEqual(data.count(packed), 1)
        offset = data.index(packed)
        data[offset:offset+32] = struct.pack('=4d', 0., 0., 0., 0.)
        data[-8:] = struct.pack('=q', zlib.adler32(data[:-8]))
        path.write_bytes(data)
        self.config.write_text(source.replace('file="state.bin"', 'restart="state.bin"'))
        self.assertIn('Invalid particle orientation', self.invoke(self.config, success=False).stderr)

    def test_rain_seed_and_restart(self):
        source = (EXAMPLE.parent / "lunar80.toml").read_text()
        source = source[:source.index("[checkpoint]")]
        source = "\n".join(line for line in source.splitlines() if not line.startswith("pre_adhesion_"))+"\n"
        source = source.replace("count = 80", "count = 4").replace("steps = 5000000", "steps = 1000")
        source = source.replace('mode = "settle_then_adhere"', 'mode = "rain"\ninterval = 2e-5')
        distributions = [
            ('uniform', ''), ('loguniform', ''), ('normal', 'radius_std=1e-5'),
            ('lognormal', 'log_sigma=0.4'),
            ('histogram', 'radius_edges=[1e-5,3e-5,5e-5,8e-5]\nradius_weights=[1,2,1]'),
        ]
        for name, parameters in distributions:
            for mode in ('clip', 'truncate'):
                with self.subTest(distribution=name, bounds_mode=mode):
                    settings = ('distribution="%s"\nradius_min=2e-5\nradius_max=6e-5\n'
                                'bounds_mode="%s"\n%s' % (name, mode, parameters))
                    case = source.replace('distribution = "fixed"', settings)
                    self.config.write_text(case)
                    self.invoke(self.config)
                    expected = self.output.read_bytes()
                    self.assertEqual(len(self.rows()), 4)
                    for row in self.rows():
                        self.assertTrue(2e-5 <= float(row["r"]) <= 6e-5)
                    self.config.write_text(case.replace("steps = 1000", "steps = 250")+
                                           '\n[checkpoint]\nfile="rain.bin"\n')
                    self.invoke(self.config)
                    self.config.write_text(case+'\n[checkpoint]\nrestart="rain.bin"\n')
                    self.invoke(self.config)
                    self.assertEqual(self.output.read_bytes(), expected)
                    changed = case.replace('bounds_mode="%s"' % mode,
                                           'bounds_mode="%s"' % ('clip' if mode == 'truncate' else 'truncate'))
                    self.config.write_text(changed+'\n[checkpoint]\nrestart="rain.bin"\n')
                    self.assertIn('checkpoint', self.invoke(self.config, success=False).stderr)
                    if name == 'histogram':
                        changed = case.replace('radius_weights=[1,2,1]', 'radius_weights=[1,3,1]')
                        self.config.write_text(changed+'\n[checkpoint]\nrestart="rain.bin"\n')
                        self.assertIn('settings differ', self.invoke(self.config, success=False).stderr)
                    self.config.write_text(case.replace("seed = 42", "seed = 43"))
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

    def sample_radii(self, parameters, count=4096, radius=3.5e-5):
        source = (EXAMPLE.parent / "lunar80.toml").read_text().split("[checkpoint]")[0]
        source = source.replace("steps = 5000000", "steps = 0").replace("count = 80", "count = %d" % count)
        source = source.replace("radius = 3.5e-5", "radius = %.17g" % radius)
        self.config.write_text(source.replace('distribution = "fixed"', parameters))
        self.invoke(self.config)
        values = [float(row["r"]) for row in self.rows()]
        self.assertEqual(len(values), count)
        self.assertTrue(all(math.isfinite(r) and r > 0 for r in values))
        return values

    def assert_radius_cdf(self, values, points, probabilities):
        # Check the whole sampled shape at multiple points, not just its mean.
        for point, probability in zip(points, probabilities):
            observed = sum(r <= point for r in values)/len(values)
            self.assertAlmostEqual(observed, probability, delta=0.025)

    def test_uniform_and_loguniform_radius_statistics(self):
        lo, hi = 1e-5, 8e-5
        probabilities = [0.1, 0.25, 0.5, 0.75, 0.9]
        for name in ('uniform', 'loguniform'):
            with self.subTest(distribution=name):
                settings = 'distribution="%s"\nradius_min=1e-5\nradius_max=8e-5' % name
                values = self.sample_radii(settings)
                self.assertTrue(all(lo <= r <= hi for r in values))
                points = [lo+(hi-lo)*p if name == 'uniform' else lo*(hi/lo)**p for p in probabilities]
                self.assert_radius_cdf(values, points, probabilities)
                # The two bounds modes coincide for these bounded distributions.
                self.assertEqual(values, self.sample_radii(settings+'\nbounds_mode="clip"'))

    def test_normal_radius_clip_and_truncate(self):
        center, sigma, lo, hi = 3.5e-5, 1e-5, 2.5e-5, 4.5e-5
        settings = 'distribution="normal"\nradius_std=1e-5\nradius_min=2.5e-5\nradius_max=4.5e-5'
        offsets = [-0.8, -0.4, 0, 0.4, 0.8]
        cdf = lambda z: 0.5*(1+math.erf(z/math.sqrt(2)))
        for mode in ('clip', 'truncate'):
            with self.subTest(bounds_mode=mode):
                values = self.sample_radii(settings+'\nbounds_mode="%s"' % mode)
                self.assertTrue(all(lo <= r <= hi for r in values))
                probabilities = [cdf(z) if mode == 'clip' else (cdf(z)-cdf(-1))/(cdf(1)-cdf(-1))
                                 for z in offsets]
                self.assert_radius_cdf(values, [center+sigma*z for z in offsets], probabilities)
                for edge in (lo, hi):
                    expected = cdf(-1) if mode == 'clip' else 0
                    self.assertAlmostEqual(values.count(edge)/len(values), expected, delta=0.025)
        # Exercise the Gaussian proposal as well as narrow-interval rejection.
        values = self.sample_radii(settings.replace('radius_std=1e-5', 'radius_std=1e-6'))
        self.assert_radius_cdf(values, [center+1e-6*z for z in offsets], [cdf(z) for z in offsets])
        # A center on one bound samples the corresponding asymmetric conditional law.
        values = self.sample_radii(settings, radius=lo)
        offsets = [0.25, 0.5, 1, 1.5, 1.75]
        self.assert_radius_cdf(values, [lo+sigma*z for z in offsets],
                               [(cdf(z)-cdf(0))/(cdf(2)-cdf(0)) for z in offsets])

    def test_lognormal_radius_clipping(self):
        median, sigma = 3.5e-5, 0.4
        lo, hi = median*math.exp(-sigma), median*math.exp(sigma)
        settings = ('distribution="lognormal"\nlog_sigma=0.4\nbounds_mode="clip"\n'
                    'radius_min=%.17g\nradius_max=%.17g' % (lo, hi))
        values = self.sample_radii(settings)
        self.assertTrue(all(lo <= r <= hi for r in values))
        offsets = [-0.8, -0.4, 0, 0.4, 0.8]
        probabilities = [0.5*(1+math.erf(z/math.sqrt(2))) for z in offsets]
        self.assert_radius_cdf(values, [median*math.exp(sigma*z) for z in offsets], probabilities)
        for edge in (lo, hi):
            self.assertAlmostEqual(values.count(edge)/len(values), 0.5*math.erfc(1/math.sqrt(2)), delta=0.025)

    def test_extreme_radius_spreads_and_clipped_centers(self):
        for name, spread in [('normal', 'radius_std'), ('lognormal', 'log_sigma')]:
            settings = ('distribution="%s"\n%s=1e300\nradius_min=3.4999999999e-5\n'
                        'radius_max=3.5000000001e-5' % (name, spread))
            for mode in ('clip', 'truncate'):
                with self.subTest(distribution=name, bounds_mode=mode):
                    values = self.sample_radii(settings+'\nbounds_mode="%s"' % mode, count=32)
                    self.assertTrue(all(3.4999999999e-5 <= r <= 3.5000000001e-5 for r in values))
            # A clipped parent mean/median can lie outside the output bounds.
            settings = ('distribution="%s"\n%s=1e-6\nradius_min=2e-5\nradius_max=6e-5\n'
                        'bounds_mode="clip"' % (name, spread))
            self.assertEqual(self.sample_radii(settings, count=16, radius=1.0), [6e-5]*16)
            self.assertEqual(self.sample_radii(settings, count=16, radius=1e-9), [2e-5]*16)

    def test_histogram_radius_weights_and_bounds(self):
        # Unequal bin widths distinguish bin counts from density heights.
        settings = ('distribution="histogram"\nradius_edges=[1e-5,2e-5,4e-5,8e-5]\n'
                    'radius_weights=[1,2,1]\nradius_min=1.5e-5\nradius_max=6e-5')
        for mode in ('clip', 'truncate'):
            with self.subTest(bounds_mode=mode):
                values = self.sample_radii(settings+'\nbounds_mode="%s"' % mode)
                self.assertTrue(all(1.5e-5 <= r <= 6e-5 for r in values))
                probabilities = [0.1875, 0.5, 0.8125] if mode == 'clip' else [1/12, 0.5, 11/12]
                self.assert_radius_cdf(values, [1.75e-5, 3e-5, 5e-5], probabilities)
                for edge in (1.5e-5, 6e-5):
                    self.assertAlmostEqual(values.count(edge)/len(values), 0.125 if mode == 'clip' else 0, delta=0.025)
                # Scaling all bin counts must leave the probability law intact.
                large = settings.replace('radius_weights=[1,2,1]', 'radius_weights=[5e307,1e308,5e307]')
                scaled = self.sample_radii(large+'\nbounds_mode="%s"' % mode)
                self.assert_radius_cdf(scaled, [1.75e-5, 3e-5, 5e-5], probabilities)
        zero_bins = ('distribution="histogram"\nradius_edges=[1e-5,2e-5,3e-5,4e-5,5e-5]\n'
                     'radius_weights=[0,1,0,0]\nradius_min=1e-5\nradius_max=6e-5')
        values = self.sample_radii(zero_bins)
        self.assertTrue(all(2e-5 <= r <= 3e-5 for r in values))
        self.assert_radius_cdf(values, [2.25e-5, 2.5e-5, 2.75e-5], [0.25, 0.5, 0.75])
        # Normalization must not lose all retained mass when excluded bins dominate.
        tiny = ('distribution="histogram"\nradius_edges=[1e-5,2e-5,3e-5]\n'
                'radius_weights=[1e308,1e-308]\nradius_min=2e-5\nradius_max=3e-5')
        values = self.sample_radii(tiny, count=32)
        self.assertTrue(all(2e-5 <= r <= 3e-5 for r in values))
        # With clipping, entirely excluded support becomes a boundary point mass.
        outside = ('distribution="histogram"\nradius_edges=[7e-5,8e-5]\nradius_weights=[1]\n'
                   'radius_min=2e-5\nradius_max=6e-5\nbounds_mode="clip"')
        self.assertEqual(self.sample_radii(outside, count=16), [6e-5]*16)

    def test_radius_distribution_examples(self):
        for name in ('radius_distribution.toml', 'radius_histogram.toml'):
            with self.subTest(example=name):
                self.config.write_text((EXAMPLE.parent / name).read_text())
                self.invoke(self.config)
                values = [float(row['r']) for row in self.rows()]
                self.assertEqual(len(values), 4096)
                self.assertTrue(all(2e-5 <= r <= 6e-5 for r in values))

    def test_invalid_radius_distributions(self):
        bounds = '\nradius_min=2e-5\nradius_max=6e-5'
        histogram = 'distribution="histogram"'+bounds
        cases = [
            'distribution="unknown"'+bounds,
            'distribution="uniform"', 'distribution="uniform"'+bounds+'\nbounds_mode="reject"',
            'distribution="uniform"'+bounds+'\nbounds_mode=1',
            'distribution="uniform"'+bounds+'\nradius_std=1e-5',
            'distribution="normal"'+bounds, 'distribution="normal"'+bounds+'\nradius_std=0',
            'distribution="normal"'+bounds+'\nradius_std=-1e-5',
            'distribution="normal"'+bounds+'\nradius_std=inf',
            'distribution="normal"'+bounds+'\nradius_std="small"',
            'distribution="normal"'+bounds+'\nradius_std=1e-5\nlog_sigma=0.2',
            'distribution="loguniform"'+bounds+'\nlog_sigma=0.2',
            'distribution="lognormal"'+bounds+'\nlog_sigma=nan',
            'distribution="normal"\nradius_std=1e-5\nradius_min=4e-5\nradius_max=6e-5',
            'distribution="lognormal"\nradius_min=1e-5\nradius_max=2e-5',
            'distribution="normal"\nradius_std=1e-5\nradius_min=0.0\nradius_max=6e-5',
            'distribution="uniform"\nradius_min=6e-5\nradius_max=2e-5',
            'distribution="loguniform"\nradius_min=2e-5\nradius_max=2e-5',
            histogram, histogram+'\nradius_edges=[2e-5,6e-5]',
            histogram+'\nradius_weights=[1]',
            histogram+'\nradius_edges=[]\nradius_weights=[]',
            histogram+'\nradius_edges=[2e-5,4e-5,6e-5]\nradius_weights=[1]',
            histogram+'\nradius_edges=[2e-5,2e-5]\nradius_weights=[1]',
            histogram+'\nradius_edges=[6e-5,2e-5]\nradius_weights=[1]',
            histogram+'\nradius_edges=[-1e-5,6e-5]\nradius_weights=[1]',
            histogram+'\nradius_edges=[2e-5,inf]\nradius_weights=[1]',
            histogram+'\nradius_edges="bins"\nradius_weights=[1]',
            histogram+'\nradius_edges=[2e-5,6e-5]\nradius_weights=[-1]',
            histogram+'\nradius_edges=[2e-5,6e-5]\nradius_weights=[0]',
            histogram+'\nradius_edges=[2e-5,6e-5]\nradius_weights=[nan]',
            histogram+'\nradius_edges=[2e-5,6e-5]\nradius_weights=["one"]',
            histogram+'\nradius_edges=[7e-5,8e-5]\nradius_weights=[1]',
        ]
        for parameter in ('bounds_mode="clip"', 'radius_std=1e-5',
                          'radius_edges=[2e-5,6e-5]', 'radius_weights=[1]'):
            cases.append('distribution="fixed"\n'+parameter)
            if parameter.startswith('radius_'):
                cases.append('distribution="uniform"'+bounds+'\n'+parameter)
            self.config.write_text(EXAMPLE.read_text().replace('[particles]', '[particles]\n'+parameter))
            self.assertIn('require [deposition]', self.invoke(self.config, success=False).stderr)
        source = (EXAMPLE.parent / "lunar80.toml").read_text().replace("steps = 5000000", "steps = 0")
        for parameters in cases:
            with self.subTest(parameters=parameters):
                self.config.write_text(source.replace('distribution = "fixed"', parameters))
                self.invoke(self.config, success=False)
                self.assertFalse(self.output.exists())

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
