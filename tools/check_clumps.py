#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Native clump integration checks; run on a compute node."""
import csv
import filecmp
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

EXE = Path(sys.argv.pop(1)).resolve()


class Clumps(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)

    def run_case(self, name, shape, extra="", positions="[[0.0,0.0,1.0]]", steps=100, dt=1e-5,
                 material="", omega="[[0.0,0.0,0.0]]", gravity="[0.0,0.0,-1.62]", success=True):
        directory = self.root / name
        directory.mkdir()
        if shape is not None:
            (directory / "shape.clump").write_text(shape)
        config = f'''[run]
dt={dt}
steps={steps}
[particles]
radius=1.0
density=1.0
positions={positions}
angular_velocities={omega}
''' + ('shape_file="shape.clump"\n' if shape is not None else '') + f'''
[domain]
gravity={gravity}
{extra}
[output]
particles_file="particles.csv"
summary_file="summary.json"
{material}
'''
        (directory / "grain.toml").write_text(config)
        result = subprocess.run([EXE, directory / "grain.toml"], capture_output=True, text=True)
        if not success:
            self.assertNotEqual(result.returncode, 0)
            return result.stderr
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with (directory / "particles.csv").open() as stream:
            return {k: float(v) for k, v in next(csv.DictReader(stream)).items()}

    def test_one_member_matches_sphere_contact(self):
        shape = f"GRAINCLUMP1\n1\n{4*np.pi/3} {8*np.pi/15} {8*np.pi/15} {8*np.pi/15} 1\n0 0 0 1\n"
        options = dict(extra="floor_offset=0.0", positions="[[0.0,0.0,0.999]]", material='''[material]
young_modulus=100000.0
poisson_ratio=0.25
[contact]
normal="hertz"
restitution=0.5
friction=0.5
''')
        a = self.run_case("sphere", None, **options)
        b = self.run_case("clump", shape, **options)
        for key in a:
            self.assertAlmostEqual(a[key], b[key], delta=1e-11, msg=key)

    def test_asymmetric_freefall_and_angular_momentum(self):
        shape = "GRAINCLUMP1\n2\n1 1 1.5 2 1\n-0.5 0 0 0.5\n0.5 0 0 0.5\n"
        result = self.run_case("free", shape, omega="[[0.3,0.4666666666666667,0.5]]", steps=1000, dt=0.001)
        self.assertAlmostEqual(result["z"], 1-1.62/2, delta=1e-12)
        self.assertAlmostEqual(result["vz"], -1.62, delta=1e-12)
        w,x,y,z = [result[k] for k in ("qw","qx","qy","qz")]
        rot=np.array([[1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)],
                      [2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x)],
                      [2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)]])
        omega=np.array([result[k] for k in ("wx","wy","wz")])
        np.testing.assert_allclose(rot @ (np.array([1,1.5,2])*(rot.T@omega)), [0.3,0.7,1], atol=1e-12)

    def test_offset_normal_contact_generates_body_torque(self):
        # One lower member on the +x side provides a positive normal force:
        # lever x force must turn the body about -y.
        shape = "GRAINCLUMP1\n2\n1 0.2 0.5 0.5 1\n0.5 0 -0.3 0.25\n-0.5 0 0.3 0.25\n"
        result = self.run_case("lever", shape, extra="floor_offset=0.0", positions="[[0.0,0.0,0.54]]",
                               gravity="[0.0,0.0,0.0]", steps=1, dt=1e-5, material='''[material]
young_modulus=10000.0
[contact]
normal="hertz"
restitution=1.0
friction=0.0
''')
        self.assertGreater(result["vz"], 0)
        self.assertLess(result["wy"], 0)
        self.assertAlmostEqual(result["wx"], 0)
        self.assertAlmostEqual(result["wz"], 0)

    def test_invalid_shape_fails(self):
        shape = "GRAINCLUMP1\n1\n1 0.4 0.4 0.4 1\n0 0 0 1\n"
        message = self.run_case("bad", shape.replace("0.4 0.4 0.4", "-1 0.4 0.4"), success=False)
        self.assertIn("positive", message)

    def test_checkpoint_preserves_angular_momentum_and_contacts(self):
        shape = "GRAINCLUMP1\n2\n1 0.2 0.5 0.5 1\n0.5 0 -0.3 0.25\n-0.5 0 0.3 0.25\n"
        material = '''contacts_file="contacts.csv"
[material]
young_modulus=10000.0
[contact]
normal="hertz"
restitution=0.5
friction=0.5
[checkpoint]
file="state.bin"
interval=5
'''
        options = dict(extra="floor_offset=0.0", positions="[[0.0,0.0,0.54]]", omega="[[0.3,0.5,0.7]]")
        self.run_case("full", shape, steps=50, material=material, **options)
        self.run_case("partial", shape, steps=23, material=material, **options)
        partial_contacts = (self.root / "partial/contacts.csv").read_text().splitlines()
        self.assertGreater(len(partial_contacts), 1, "split while a contact is active")
        restart = material + 'restart="../partial/state.bin"\n'
        self.run_case("continued", shape, steps=50, material=restart, **options)
        for artifact in ("particles.csv", "particles.csv.beads.csv", "contacts.csv", "summary.json", "state.bin"):
            self.assertEqual((self.root / "full" / artifact).read_bytes(),
                             (self.root / "continued" / artifact).read_bytes(), artifact)
        changed_shape = shape.replace("1 0.2 0.5 0.5 1", "2 0.2 0.5 0.5 1")
        error = self.run_case("changed", changed_shape, steps=50, material=restart, success=False, **options)
        self.assertIn("Restart shape contents differ", error)
        # With resume="auto", rerunning the stopped run in place continues from its own checkpoint.
        config = self.root / "partial/grain.toml"
        config.write_text(config.read_text().replace("steps=23", "steps=50")
                          .replace("interval=5\n", 'interval=5\nresume="auto"\n'))
        result = subprocess.run([EXE, config], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("Resuming from", result.stdout)
        for artifact in ("particles.csv", "particles.csv.beads.csv", "contacts.csv", "summary.json", "state.bin"):
            self.assertEqual((self.root / "full" / artifact).read_bytes(),
                             (self.root / "partial" / artifact).read_bytes(), artifact)

    def test_pair_collision_conserves_total_momentum_and_torque(self):
        shape = "GRAINCLUMP1\n2\n1 0.2 0.5 0.5 1\n0.5 0 -0.3 0.25\n-0.5 0 0.3 0.25\n"
        self.run_case("pair", shape, positions="[[0.0,0.0,0.0],[1.4,0.1,-0.6]]",
                      omega="[[0.0,0.0,0.0],[0.0,0.0,0.0]]", gravity="[0.0,0.0,0.0]",
                      steps=200, dt=1e-5, material='''[material]
young_modulus=10000.0
[contact]
normal="hertz"
restitution=0.5
friction=0.5
''')
        linear = np.zeros(3)
        angular = np.zeros(3)
        with (self.root / 'pair' / 'particles.csv').open() as stream:
            for row in csv.DictReader(stream):
                values = {k: float(v) for k,v in row.items()}
                x = np.array([values[k] for k in ('x','y','z')])
                v = np.array([values[k] for k in ('vx','vy','vz')])
                omega = np.array([values[k] for k in ('wx','wy','wz')])
                w,a,b,c = [values[k] for k in ('qw','qx','qy','qz')]
                rot = np.array([[1-2*(b*b+c*c),2*(a*b-w*c),2*(a*c+w*b)],
                                [2*(a*b+w*c),1-2*(a*a+c*c),2*(b*c-w*a)],
                                [2*(a*c-w*b),2*(b*c+w*a),1-2*(a*a+b*b)]])
                linear += v
                angular += np.cross(x,v) + rot @ (np.array([.2,.5,.5])*(rot.T@omega))
        np.testing.assert_allclose(linear, 0, atol=1e-12)
        np.testing.assert_allclose(angular, 0, atol=1e-10)

    def test_one_member_matches_sphere_under_vibration(self):
        # Gamma = A (2 pi f)^2 / g ~ 24: the sphere leaves the floor and lands again.
        shape = f"GRAINCLUMP1\n1\n{4*np.pi/3} {8*np.pi/15} {8*np.pi/15} {8*np.pi/15} 1\n0 0 0 1\n"
        material = '''[material]
young_modulus=100000.0
poisson_ratio=0.25
[contact]
normal="hertz"
restitution=0.5
friction=0.5
[vibration]
amplitude=[0.002,0.0,0.01]
frequency_hz=10.0
start_time=0.0
cycles=2
ramp_cycles=1
'''
        options = dict(extra="floor_offset=0.0", positions="[[0.0,0.0,0.999]]", steps=25000, material=material)
        a = self.run_case("sphere-vib", None, **options)
        b = self.run_case("clump-vib", shape, **options)
        still = self.run_case("clump-still", shape, **{**options, "material": material.replace(
            "amplitude=[0.002,0.0,0.01]", "amplitude=[0.0,0.0,0.0]")})
        self.assertGreater(abs(b["x"]-still["x"])+abs(b["z"]-still["z"]), 1e-4)
        for key in a:
            self.assertAlmostEqual(a[key], b[key], delta=1e-9, msg=key)

    def test_settle_waits_for_zero_amplitude_window(self):
        shape = f"GRAINCLUMP1\n1\n{4*np.pi/3} {8*np.pi/15} {8*np.pi/15} {8*np.pi/15} 1.5\n0 0 0 1\n"
        end = {}
        for name, window in (("plain", ""), ("window", "[vibration]\namplitude=[0.0,0.0,0.0]\n"
                             "frequency_hz=10.0\nstart_time=5.0\ncycles=4\nramp_cycles=1\n")):
            directory = self.root / name
            directory.mkdir()
            (directory / "shape.clump").write_text(shape)
            (directory / "grain.toml").write_text(f'''[run]
dt=1e-4
steps=80000
[domain]
gravity=[0.0,0.0,-1.62]
lengths=[10.0,10.0,0.0]
periodic_axes=["x","y"]
floor_offset=0.0
[particles]
shape_file="shape.clump"
count=2
radius=1.0
density=1.0
[material]
young_modulus=100000.0
poisson_ratio=0.25
[contact]
normal="hertz"
restitution=0.5
friction=0.5
[deposition]
mode="settle"
seed=3
height=0.01
kinetic_scope="total"
kinetic_tolerance=1e-8
force_tolerance=1e-2
overlap_tolerance=0.05
check_interval=100
quiet_checks=5
[output]
particles_file="particles.csv"
summary_file="summary.json"
diagnostics_file="diagnostics.csv"
{window}''')
            result = subprocess.run([EXE, directory / "grain.toml"], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            summary = json.loads((directory / "summary.json").read_text())
            self.assertEqual(summary["status"], "converged")
            end[name] = summary["time_s"]
            with (directory / "diagnostics.csv").open() as stream:
                rows = list(csv.DictReader(stream))
            self.assertTrue(all(float(r[k]) == 0.0 for r in rows for k in r if k.startswith("box_")))
        self.assertLess(end["plain"], 5.4)
        self.assertGreaterEqual(end["window"], 5.4)

    ADHESIVE = '''[material]
young_modulus=100000.0
poisson_ratio=0.25
[contact]
normal="hertz"
restitution=0.5
friction=0.5
[adhesion]
model="constant"
pull_off_force={force}
{merge}'''

    def test_one_member_matches_sphere_with_constant_adhesion(self):
        # Fc ~ 3 x weight pulls the resting sphere deeper into the floor than its weight alone.
        shape = f"GRAINCLUMP1\n1\n{4*np.pi/3} {8*np.pi/15} {8*np.pi/15} {8*np.pi/15} 1\n0 0 0 1\n"
        options = dict(extra="floor_offset=0.0", positions="[[0.0,0.0,0.999]]", steps=3000,
                       material=self.ADHESIVE.format(force=20.0, merge=""))
        a = self.run_case("sphere-adh", None, **options)
        b = self.run_case("clump-adh", shape, **options)
        plain = self.run_case("clump-noadh", shape, **{**options, "material": options["material"].split("[adhesion]")[0]})
        self.assertLess(b["z"], plain["z"] - 1e-5)
        for key in a:
            self.assertAlmostEqual(a[key], b[key], delta=1e-11, msg=key)

    def dumbbell_runs(self, name, positions, extra, merge_ratios, bodies=1):
        # Two proxies 1.0 apart (body radius 1): they touch a neighbour at two points 1.0 apart.
        shape = "GRAINCLUMP1\n2\n1 0.1 0.3 0.3 1\n-0.5 0 0 0.25\n0.5 0 0 0.25\n"
        out = {}
        for label, force, ratio in merge_ratios:
            merge = "" if ratio is None else f"clump_merge_ratio={ratio}\n"
            omega = "[" + ",".join(["[0.0,0.0,0.0]"] * bodies) + "]"
            out[label] = self.run_case(f"{name}-{label}", shape, extra=extra, positions=positions, omega=omega,
                                       gravity="[0.0,0.0,0.0]", steps=20000, dt=1e-4,
                                       material=self.ADHESIVE.format(force=force, merge=merge))
        return out

    def test_close_proxy_contacts_share_one_pull_off_on_the_floor(self):
        runs = self.dumbbell_runs("floor", "[[0.0,0.0,0.249]]", "floor_offset=0.0", [
            ("merged", 1.0, 1.1), ("half", 0.5, 0.0), ("separate", 1.0, 0.9), ("perbead", 1.0, 0.0)])
        for key in runs["merged"]:
            self.assertAlmostEqual(runs["merged"][key], runs["half"][key], delta=1e-12, msg=key)
            self.assertAlmostEqual(runs["separate"][key], runs["perbead"][key], delta=1e-12, msg=key)
        # Two full pull-off forces press the body deeper than one shared force.
        self.assertLess(runs["perbead"]["z"], runs["merged"]["z"] - 1e-5)

    def test_close_proxy_contacts_share_one_pull_off_between_bodies(self):
        # Two parallel dumbbells side by side in y; no floor, no gravity.
        runs = self.dumbbell_runs("pair", "[[0.0,0.0,0.0],[0.0,0.499,0.0]]", "", [
            ("merged", 1.0, 1.1), ("half", 0.5, 0.0), ("perbead", 1.0, 0.0)], bodies=2)
        for key in runs["merged"]:
            self.assertAlmostEqual(runs["merged"][key], runs["half"][key], delta=1e-12, msg=key)
        with (self.root / "pair-merged" / "particles.csv").open() as stream:
            merged = list(csv.DictReader(stream))
        with (self.root / "pair-perbead" / "particles.csv").open() as stream:
            perbead = list(csv.DictReader(stream))
        gap = lambda rows: float(rows[1]["y"]) - float(rows[0]["y"])
        self.assertLess(gap(perbead), gap(merged) - 1e-5)

    def test_settle_then_adhere_switches_adhesion_on_at_rest(self):
        shape = f"GRAINCLUMP1\n1\n{4*np.pi/3} {8*np.pi/15} {8*np.pi/15} {8*np.pi/15} 1.5\n0 0 0 1\n"
        directory = self.root / "sta"
        directory.mkdir()
        (directory / "shape.clump").write_text(shape)
        (directory / "grain.toml").write_text('''[run]
dt=1e-4
steps=80000
[domain]
gravity=[0.0,0.0,-1.62]
lengths=[10.0,10.0,0.0]
periodic_axes=["x","y"]
floor_offset=0.0
[particles]
shape_file="shape.clump"
count=2
radius=1.0
density=1.0
[material]
young_modulus=100000.0
poisson_ratio=0.25
[contact]
normal="hertz"
restitution=0.5
friction=0.5
[adhesion]
model="constant"
pull_off_force=20.0
[deposition]
mode="settle_then_adhere"
seed=3
height=0.01
kinetic_scope="total"
kinetic_tolerance=1e-8
force_tolerance=1e-2
overlap_tolerance=0.05
check_interval=100
quiet_checks=5
[output]
particles_file="particles.csv"
summary_file="summary.json"
diagnostics_file="diagnostics.csv"
''')
        result = subprocess.run([EXE, directory / "grain.toml"], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("Adhesion enabled after settling", result.stdout)
        self.assertEqual(json.loads((directory / "summary.json").read_text())["status"], "converged")
        with (directory / "diagnostics.csv").open() as stream:
            flags = [int(r["adhesion_active"]) for r in csv.DictReader(stream)]
        switch = flags.index(1)
        self.assertGreater(switch, 0)
        self.assertTrue(all(f == 0 for f in flags[:switch]) and all(f == 1 for f in flags[switch:]))

    def test_unsupported_adhesion_settings_fail(self):
        shape = "GRAINCLUMP1\n1\n1 0.4 0.4 0.4 1\n0 0 0 1\n"
        jkr = self.run_case("jkr", shape, success=False, material='''[material]
young_modulus=100000.0
[contact]
normal="hertz"
restitution=0.5
friction=0.5
[adhesion]
model="jkr"
work_of_adhesion=0.01
''')
        self.assertIn("constant", jkr)
        sphere = self.run_case("sphere-merge", None, success=False,
                               material=self.ADHESIVE.format(force=1.0, merge="clump_merge_ratio=0.3\n"))
        self.assertIn("only to rigid clumps", sphere)


# Two beads of radius 0.5 along the body y axis (a dumbbell of unit equivalent scale).
VOLUME = 2 * 4 * np.pi / 3 * 0.125
DUMBBELL = (f"GRAINCLUMP1\n2\n{VOLUME!r} {0.35*VOLUME!r} {0.1*VOLUME!r} {0.35*VOLUME!r} 1.0\n"
            "0 -0.5 0 0.5\n0 0.5 0 0.5\n")
SPHERE = f"GRAINCLUMP1\n1\n{4*np.pi/3!r} {8*np.pi/15!r} {8*np.pi/15!r} {8*np.pi/15!r} 1\n0 0 0 1\n"


class WheelOnClumps(unittest.TestCase):
    """A wheel of radius 30 (unit-scale bodies, E = 1e5) on sphere clumps."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)

    def run_wheel(self, name, shape, positions, wheel, steps=500, gravity=-1.62, floor=False, lengths=(100.0, 6.0),
                  checkpoint="", success=True, extra="", directory=None):
        directory = directory or self.root / name
        directory.mkdir(exist_ok=True)
        if shape is not None:
            (directory / "shape.clump").write_text(shape)
        config = f"""[run]
dt = 1e-3
steps = {steps}
[domain]
gravity = [0.0, 0.0, {gravity}]
lengths = [{lengths[0]}, {lengths[1]}, 0.0]
periodic_axes = ["x", "y"]
{"floor_offset = 0.0" if floor else ""}
[particles]
radius = 1.0
density = 1.0
positions = {positions}
{'shape_file = "shape.clump"' if shape is not None else ""}
[material]
young_modulus = 1e5
poisson_ratio = 0.25
[contact]
normal = "hertz"
restitution = 0.5
friction = 0.5
{extra}
[output]
particles_file = "particles.csv"
contacts_file = "contacts.csv"
summary_file = "summary.json"
"""
        if wheel is not None:
            config += 'wheel_file = "wheel.csv"\nwheel_interval = 100\n[wheel]\nradius = 30.0\n' + wheel
        config += checkpoint
        (directory / "grain.toml").write_text(config)
        result = subprocess.run([EXE, directory / "grain.toml"], capture_output=True, text=True)
        if not success:
            self.assertNotEqual(result.returncode, 0, result.stdout)
            return result.stderr
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return directory

    @staticmethod
    def table(path):
        with Path(path).open() as stream:
            return list(csv.DictReader(stream))

    def test_one_member_clump_matches_sphere_on_spinning_wheel(self):
        wheel = "center = [50.0, 3.0, 0.0]\nspeed = 0.0\nangular_velocity = 0.05\n"
        sphere = self.run_wheel("sphere", None, "[[50.0, 3.0, 31.0]]", wheel)
        clump = self.run_wheel("clump", SPHERE, "[[50.0, 3.0, 31.0]]", wheel)
        a, b = self.table(sphere / "particles.csv")[0], self.table(clump / "particles.csv")[0]
        for key in a:
            self.assertAlmostEqual(float(a[key]), float(b[key]), delta=1e-9, msg=key)
        # The surface moves +x on top (omega R = 1.5) and drags the body forward.
        self.assertGreater(float(b["vx"]), 0.3)
        for row_a, row_b in zip(self.table(sphere / "wheel.csv"), self.table(clump / "wheel.csv")):
            for key in ("fx_n", "fz_n", "torque_y_n_m", "fz_mean_n"):
                self.assertAlmostEqual(float(row_a[key]), float(row_b[key]),
                                       delta=1e-8*abs(float(row_a["fz_n"])) + 1e-15, msg=key)

    def test_spinning_wheel_drags_a_clump_from_below(self):
        wheel = "center = [50.0, 3.0, 0.0]\nspeed = 0.0\nangular_velocity = 0.05\n"
        directory = self.run_wheel("below", DUMBBELL, "[[50.0, 3.0, -30.5]]", wheel, gravity=1.62)
        body = self.table(directory / "particles.csv")[0]
        last = self.table(directory / "wheel.csv")[-1]
        # The bottom surface moves -x: the body follows it and pushes the wheel forward.
        self.assertLess(float(body["vx"]), -0.3)
        self.assertGreater(float(last["fx_n"]), 0.0)
        self.assertLess(float(last["torque_y_n_m"]), 0.0)
        self.assertEqual(int(last["contacts"]), 2)

    def test_clump_rests_on_the_rim_and_on_a_grouser(self):
        weight = 1.62 * VOLUME
        cases = [("rim", "center = [50.0, 3.0, 0.0]\nspeed = 0.0\nangular_velocity = 0.0\n",
                  "[[50.0, 3.0, 30.5]]", -1),
                 ("grouser", "center = [50.0, 3.0, 0.0]\nspeed = 0.0\nangular_velocity = 0.0\ngrousers = 4\n"
                  "grouser_height = 3.0\ngrouser_thickness = 1.0\ninitial_angle = 4.71238898038469\n",
                  "[[50.0, 3.0, 33.5]]", -5)]
        for name, wheel, position, part in cases:
            with self.subTest(part=name):
                directory = self.run_wheel(name, DUMBBELL, position, wheel, steps=5000)
                contacts = self.table(directory / "contacts.csv")
                self.assertEqual([int(row["j"]) for row in contacts], [part, part])
                last = self.table(directory / "wheel.csv")[-1]
                self.assertAlmostEqual(float(last["fz_n"]) / weight, -1.0, delta=1e-6)
                self.assertAlmostEqual(float(last["fx_n"]), 0.0, delta=1e-12)
                body = self.table(directory / "particles.csv")[0]
                self.assertLess(abs(float(body["vz"])), 1e-6)
                self.assertAlmostEqual(float(body["x"]), 50.0, delta=1e-9)

    def test_parallel_proxy_updates_preserve_contact_order(self):
        # Over 1000 bodies: no quadratic body mask. The first row straddles
        # the y seam, and the spinning rim touches beads above the floor.
        positions = "[" + ", ".join(f"[{float(i)}, {2*j + 0.25}, 0.499]"
                                     for j in range(16) for i in range(64)) + "]"
        wheel = "center = [32.0, 16.0, 30.998]\nspeed = 0.0\nangular_velocity = 0.01\n"
        runs = []
        for threads in ("1", "4"):
            with patch.dict(os.environ, OMP_NUM_THREADS=threads, OMP_DYNAMIC="FALSE"):
                runs.append(self.run_wheel("threads-" + threads, DUMBBELL, positions, wheel,
                                           steps=10, lengths=(66.0, 32.0), floor=True,
                                           extra='[adhesion]\nmodel="constant"\npull_off_force=0.01\n',
                                           checkpoint='[checkpoint]\nfile="state.bin"\n'))
        self.assertGreater(int(self.table(runs[0] / "wheel.csv")[0]["contacts"]), 0)
        for name in ("particles.csv", "particles.csv.beads.csv", "contacts.csv", "wheel.csv",
                     "summary.json", "state.bin"):
            self.assertTrue(filecmp.cmp(runs[0] / name, runs[1] / name, shallow=False), name)

    def test_load_mode_on_clumps(self):
        weight = 1.62 * VOLUME
        load = 10 * weight
        wheel = (f"center = [50.0, 3.0, 31.0]\nspeed = 0.0\nangular_velocity = 0.0\nvertical = \"load\"\n"
                 f"load = {load!r}\nmass = {load/1.62!r}\n")
        directory = self.run_wheel("load", DUMBBELL, "[[50.0, 1.5, 0.5], [50.0, 4.5, 0.5]]", wheel, steps=20000,
                                   floor=True)
        last = self.table(directory / "wheel.csv")[-1]
        self.assertAlmostEqual(float(last["fz_mean_n"]) / load, 1.0, delta=1e-3)
        self.assertLess(abs(float(last["vz_m_s"])), 1e-4)
        self.assertLess(float(last["z_m"]), 31.0)
        self.assertEqual(int(last["contacts"]), 4)

    def bed(self):
        return "[" + ", ".join(f"[{35.0 + 3*i}, 3.0, 0.5]" for i in range(10)) + "]"

    def test_restart_and_a_wheel_on_a_clump_bed_checkpoint(self):
        # The wheel spins in place; its grousers sweep through the row of dumbbells (one starts
        # 0.26 above the dumbbell at x = 47) and reach 0.5 above the floor at the bottom.
        wheel = ("center = [40.0, 3.0, 31.0]\nspeed = 0.0\nangular_velocity = 1.0\nstart_time = 0.2\n"
                 "ramp_time = 0.2\ngrousers = 6\ngrouser_height = 0.5\ngrouser_thickness = 0.5\n"
                 "initial_angle = 0.3\n")
        options = dict(floor=True)
        reference = self.run_wheel("reference", DUMBBELL, self.bed(), wheel, steps=2000, **options)
        rows = (reference / "wheel.csv").read_text().splitlines(keepends=True)
        # Grouser strikes are short: the rows between them show them through the interval means.
        table = self.table(reference / "wheel.csv")
        self.assertGreaterEqual(sum(int(row["contacts"]) > 0 for row in table), 1)
        self.assertGreaterEqual(sum(float(row["fz_mean_n"]) != 0.0 for row in table), 2)
        self.run_wheel("part", DUMBBELL, self.bed(), wheel, steps=1000, checkpoint='[checkpoint]\nfile = "state.bin"\n',
                       **options)
        continued = self.run_wheel("continued", DUMBBELL, self.bed(), wheel, steps=2000,
                                   checkpoint='[checkpoint]\nrestart = "../part/state.bin"\n', **options)
        for name in ("particles.csv", "contacts.csv", "summary.json"):
            self.assertEqual((continued / name).read_bytes(), (reference / name).read_bytes(), name)
        self.assertEqual((continued / "wheel.csv").read_text(), rows[0] + "".join(rows[12:]))
        # A clump bed settled without a wheel receives one at its checkpoint step.
        self.run_wheel("bed", DUMBBELL, self.bed(), None, steps=500, checkpoint='[checkpoint]\nfile = "bed.bin"\n',
                       **options)
        added = self.run_wheel("added", DUMBBELL, self.bed(), wheel, steps=800,
                               checkpoint='[checkpoint]\nrestart = "../bed/bed.bin"\n', **options)
        self.assertEqual([int(row["step"]) for row in self.table(added / "wheel.csv")], [500, 600, 700, 800])
        error = self.run_wheel("bare", DUMBBELL, self.bed(), None, steps=2000, success=False,
                               checkpoint='[checkpoint]\nrestart = "../part/state.bin"\n', **options)
        self.assertIn("contains a wheel", error)
        changed = wheel.replace("angular_velocity = 1.0", "angular_velocity = 1.1")
        error = self.run_wheel("changed", DUMBBELL, self.bed(), changed, steps=2000, success=False,
                               checkpoint='[checkpoint]\nrestart = "../part/state.bin"\n', **options)
        self.assertIn("[wheel] settings differ", error)

    def test_wheel_rejections_for_bodies(self):
        wheel = "center = [33.0, 3.0, 0.0]\nspeed = 0.0\nangular_velocity = 0.0\n"
        error = self.run_wheel("levelset", "GRAINLS1", "[[33.0, 3.0, 31.0]]", wheel, success=False)
        self.assertIn("level-set bodies are not implemented", error)
        big = "GRAINCLUMP1\n1\n4.18879 1.67 1.67 1.67 2.0\n0 0 0 2.0\n"
        error = self.run_wheel("big", big, "[[33.0, 3.0, 33.0]]", wheel, lengths=(66.0, 10.0), success=False)
        self.assertIn("four bead radii", error)
        error = self.run_wheel("rolling", DUMBBELL, "[[33.0, 3.0, 31.0]]", wheel, success=False,
                               extra="[rolling]\nfriction = 0.1")
        self.assertIn("rolling", error)


if __name__ == "__main__":
    unittest.main()
