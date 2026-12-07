#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Native clump integration checks; run on a compute node."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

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


if __name__ == "__main__":
    unittest.main()
