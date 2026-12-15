#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Native level-set body checks; run on a compute node.

    check_levelset.py GRAIN_SIM SHAPES_DIR [unittest options]

SHAPES_DIR holds GRAINLS1 files of the bundled models (``grain models levelset all --output DIR``);
compact-01, elongated-04 and flat-01 are used. The level-set sphere is built here (numpy only).
"""
import csv
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from grain_dem import levelset  # noqa: E402

EXE = Path(sys.argv.pop(1)).resolve()
SHAPES = Path(sys.argv.pop(1)).resolve()
SPHERE_CLUMP = f"GRAINCLUMP1\n1\n{4*math.pi/3} {8*math.pi/15} {8*math.pi/15} {8*math.pi/15} 1\n0 0 0 1\n"
MATERIAL = '''[material]
young_modulus={young}
poisson_ratio=0.25
[contact]
normal="hertz"
restitution={e}
friction={mu}
'''


def rotation(q):
    w, x, y, z = np.asarray(q) / np.linalg.norm(q)
    return np.array([[1-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)],
                     [2*(x*y+w*z), 1-2*(x*x+z*z), 2*(y*z-w*x)],
                     [2*(x*z-w*y), 2*(y*z+w*x), 1-2*(x*x+y*y)]])


class LevelSet(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory()
        cls.root = Path(cls.temporary.name)
        levelset.write(cls.root / "sphere.levelset", levelset.sphere())
        (cls.root / "sphere.clump").write_text(SPHERE_CLUMP)
        for name in ("compact-01", "elongated-04", "flat-01"):
            (cls.root / f"{name}.levelset").symlink_to(SHAPES / f"{name}.levelset")

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def run_case(self, name, shapes, *, positions, velocities, omega, orientations=None, ids=None, steps, dt,
                 gravity="[0.0,0.0,-1.62]", domain="", material="", extra="", success=True, threads=None):
        directory = self.root / name
        directory.mkdir()
        files = ",".join(f'"../{s}"' for s in shapes)
        config = f'''[run]
dt={dt}
steps={steps}
[particles]
radius=1.0
density=1.0
positions={positions}
velocities={velocities}
angular_velocities={omega}
shape_files=[{files}]
''' + (f"orientations={orientations}\n" if orientations else "") + (f"shape_ids={ids}\n" if ids else "") + f'''
[domain]
gravity={gravity}
{domain}
[output]
particles_file="particles.csv"
summary_file="summary.json"
contacts_file="contacts.csv"
diagnostics_file="diagnostics.csv"
{material}
{extra}
'''
        (directory / "grain.toml").write_text(config)
        env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE") if threads else None
        result = subprocess.run([EXE, directory / "grain.toml"], capture_output=True, text=True, cwd=directory, env=env)
        (directory / "stdout.txt").write_text(result.stdout)
        if not success:
            self.assertNotEqual(result.returncode, 0, result.stdout)
            return result.stdout + result.stderr
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with (directory / "particles.csv").open() as stream:
            return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]

    def assertNoLateContacts(self, name):
        # Ordinary contacts are found as they touch: none starts its force from an offset.
        out = (self.root / name / "stdout.txt").read_text()
        self.assertRegex(out, r"found late \(force from an offset\): 0,", out)

    def assertStatesClose(self, a, b, rel=1e-3, scale=1.0):
        for ra, rb in zip(a, b):
            for key in ("x", "y", "z", "vx", "vy", "vz", "wx", "wy", "wz"):
                self.assertAlmostEqual(ra[key], rb[key], delta=rel * scale, msg=key)

    # --- the level-set sphere against the sphere contact law (1-member clump = sphere) ---
    def test_sphere_floor_impact_matches_sphere(self):
        case = dict(positions="[[0.0,0.0,1.05]]", velocities="[[0.3,0.0,-1.0]]", omega="[[0.0,0.0,0.4]]",
                    steps=20000, dt=1e-5, domain="floor_offset=0.0",
                    material=MATERIAL.format(young=1e5, e=0.5, mu=0.5))
        a = self.run_case("floor-sphere", ["sphere.clump"], **case)
        b = self.run_case("floor-ls", ["sphere.levelset"], **case)
        self.assertGreater(a[0]["vz"], 0.3)                      # it bounced
        self.assertStatesClose(a, b)
        self.assertNoLateContacts("floor-ls")

    def test_sphere_pair_impact_matches_spheres(self):
        case = dict(positions="[[0.0,0.0,0.0],[2.05,0.6,0.3]]", velocities="[[0.5,0.0,0.0],[-0.5,0.0,0.0]]",
                    omega="[[0.0,0.0,1.0],[0.5,0.0,0.0]]", steps=20000, dt=1e-5, gravity="[0.0,0.0,0.0]",
                    material=MATERIAL.format(young=1e5, e=0.5, mu=0.5))
        a = self.run_case("pair-sphere", ["sphere.clump"], ids="[1,1]", **case)
        b = self.run_case("pair-ls", ["sphere.levelset"], ids="[1,1]", **case)
        self.assertLess(a[0]["vx"], 0.4)                         # they collided
        self.assertStatesClose(a, b)
        self.assertNoLateContacts("pair-ls")

    def test_periodic_image_pair_matches_spheres(self):
        case = dict(positions="[[0.4,0.0,0.0],[7.55,0.5,0.0]]", velocities="[[-0.5,0.0,0.0],[0.5,0.0,0.0]]",
                    omega="[[0.0,0.0,0.0],[0.0,0.0,0.0]]", steps=20000, dt=1e-5, gravity="[0.0,0.0,0.0]",
                    domain="lengths=[9.0,9.0,9.0]\nperiodic_axes=['x','y']",
                    material=MATERIAL.format(young=1e5, e=0.5, mu=0.5))
        a = self.run_case("periodic-sphere", ["sphere.clump"], ids="[1,1]", **case)
        b = self.run_case("periodic-ls", ["sphere.levelset"], ids="[1,1]", **case)
        self.assertGreater(a[0]["vx"], -0.4)                     # they collided across the boundary
        self.assertStatesClose(a, b)

    def test_constant_adhesion_matches_sphere(self):
        # Lands slowly; with Bo = 20 it sticks to the floor at the adhesive equilibrium overlap.
        fc = 20 * (4 * math.pi / 3) * 1.62
        case = dict(positions="[[0.0,0.0,1.002]]", velocities="[[0.05,0.0,-0.2]]", omega="[[0.0,0.0,0.0]]",
                    steps=50000, dt=1e-5, domain="floor_offset=0.0",
                    material=MATERIAL.format(young=1e5, e=0.5, mu=0.5) + f"[adhesion]\nmodel=\"constant\"\n"
                    f"pull_off_force={fc}\n")
        a = self.run_case("adh-sphere", ["sphere.clump"], **case)
        b = self.run_case("adh-ls", ["sphere.levelset"], **case)
        self.assertLess(a[0]["z"], 1.0)                          # held in contact
        self.assertStatesClose(a, b)

    # --- irregular Apollo shapes ---
    def body_frame(self, name):
        return levelset.read(SHAPES / f"{name}.levelset")

    def momenta(self, rows, names):
        linear = np.zeros(3)
        angular = np.zeros(3)
        energy = 0.0
        for row, name in zip(rows, names):
            shape = self.body_frame(name) if name != "sphere" else levelset.sphere()
            m = shape["volume"]
            x = np.array([row["x"], row["y"], row["z"]])
            v = np.array([row["vx"], row["vy"], row["vz"]])
            w = np.array([row["wx"], row["wy"], row["wz"]])
            r = rotation([row["qw"], row["qx"], row["qy"], row["qz"]])
            spin = r @ (np.asarray(shape["inertia"]) * (r.T @ w))
            linear += m * v
            angular += m * np.cross(x, v) + spin
            energy += 0.5 * m * v @ v + 0.5 * w @ spin
        return linear, angular, energy

    def irregular_pair(self, name, e, mu, young):
        positions = "[[0.0,0.0,0.0],[3.0,0.4,-0.3]]"
        velocities = "[[0.5,0.0,0.0],[-0.5,0.0,0.1]]"
        omega = "[[0.0,0.3,0.0],[0.2,0.0,-0.4]]"
        orientations = "[[1.0,0.0,0.0,0.0],[0.8,0.6,0.0,0.0]]"
        start = [dict(x=0, y=0, z=0, vx=0.5, vy=0, vz=0, wx=0, wy=0.3, wz=0, qw=1, qx=0, qy=0, qz=0),
                 dict(x=3.0, y=0.4, z=-0.3, vx=-0.5, vy=0, vz=0.1, wx=0.2, wy=0, wz=-0.4, qw=0.8, qx=0.6, qy=0,
                      qz=0)]
        end = self.run_case(name, ["compact-01.levelset", "elongated-04.levelset"], ids="[1,2]",
                            positions=positions, velocities=velocities, omega=omega, orientations=orientations,
                            steps=60000, dt=1e-5, gravity="[0.0,0.0,0.0]",
                            material=MATERIAL.format(young=young, e=e, mu=mu))
        names = ["compact-01", "elongated-04"]
        return self.momenta(start, names), self.momenta(end, names)

    def test_irregular_elastic_pair_conserves_momentum_and_energy(self):
        (p0, l0, e0), (p1, l1, e1) = self.irregular_pair("elastic", 1.0, 0.0, 1e7)
        self.assertNoLateContacts("elastic")
        self.assertGreater(np.linalg.norm(p1 - [0, 0, 0.1 * 4 * math.pi / 3]), -1)   # finite
        np.testing.assert_allclose(p1, p0, atol=1e-9)
        np.testing.assert_allclose(l1, l0, atol=1e-8)
        with (self.root / "elastic" / "contacts.csv").open() as f:
            self.assertEqual(len(list(csv.DictReader(f))), 0)    # separated again
        self.assertLess(abs(e1 / e0 - 1), 2e-3, (e0, e1))

    def test_irregular_frictional_pair_conserves_momentum(self):
        (p0, l0, e0), (p1, l1, e1) = self.irregular_pair("friction", 0.5, 0.5, 1e7)
        np.testing.assert_allclose(p1, p0, atol=1e-9)
        np.testing.assert_allclose(l1, l0, atol=1e-8)
        self.assertLess(e1, 0.99 * e0)                           # dissipated

    def test_irregular_grain_settles_on_floor(self):
        # A flat grain dropped lying down (z extent -0.73..0.76) with spin, under 10 x lunar gravity.
        # Single grains keep rocking slowly on two or three points (as sphere-proxy clumps do), so
        # the check is dissipation, quasi-static support and no penetration, not full rest.
        g = 16.2
        rows = self.run_case("settle", ["flat-01.levelset"], positions="[[0.0,0.0,0.85]]",
                             velocities="[[0.1,0.0,-0.3]]", omega="[[0.2,0.3,0.1]]", steps=400000, dt=1e-5,
                             gravity=f"[0.0,0.0,{-g}]", domain="floor_offset=0.0",
                             material=MATERIAL.format(young=1e6, e=0.5, mu=0.5))
        shape = self.body_frame("flat-01")
        m = shape["volume"]
        start = 0.5 * m * (0.1 ** 2 + 0.3 ** 2) + 0.5 * float(np.sum(shape["inertia"] * np.array([0.2, 0.3, 0.1]) ** 2)) \
            + m * g * 0.85
        _, _, kinetic = self.momenta(rows, ["flat-01"])
        self.assertLess(kinetic + m * g * rows[0]["z"], start - 0.05 * m * g)   # dissipated
        with (self.root / "settle" / "diagnostics.csv").open() as f:
            diag = list(csv.DictReader(f))
        self.assertLess(max(float(r["max_overlap_ratio"]) for r in diag), 0.02)
        self.assertLess(kinetic, 0.01 * m * g)
        with (self.root / "settle" / "contacts.csv").open() as f:
            contacts = list(csv.DictReader(f))
        self.assertGreaterEqual(len(contacts), 2)
        self.assertAlmostEqual(sum(float(c["fn_n"]) for c in contacts) / (m * g), 1.0, delta=0.25)
        self.assertTrue(0.6 < rows[0]["z"] < 0.8)                # lying on the floor, not sunk

    # --- node lists (list_skin) change the cost, never the result ---
    def test_node_lists_do_not_change_results(self):
        # Eight Apollo bodies in a periodic box fall, cross the boundary, stick (constant adhesion)
        # and pile on the floor. Outputs with node lists (default and a wide skin) must be
        # byte-identical to scanning every node of every pair each step (list_skin = 0).
        positions = ("[[1.5,1.5,1.8],[5.5,1.5,1.9],[1.5,5.5,2.0],[5.5,5.5,1.8],"
                     "[3.5,3.5,4.6],[7.5,3.5,4.8],[3.5,7.5,4.7],[7.5,7.5,4.6]]")
        velocities = ("[[1.0,0.0,0.0],[0.0,-1.0,0.0],[-0.8,0.3,0.0],[0.0,0.0,0.0],"
                      "[0.5,0.5,-0.5],[-1.0,0.0,0.0],[0.0,0.8,-0.3],[0.3,-0.3,0.0]]")
        omega = ("[[0.0,0.0,1.0],[0.5,0.0,0.0],[0.0,0.5,0.0],[0.0,0.0,0.0],"
                 "[0.3,0.3,0.0],[0.0,0.0,-0.5],[0.2,0.0,0.4],[0.0,0.0,0.0]]")
        orientations = ("[[1.0,0.0,0.0,0.0],[0.8,0.6,0.0,0.0],[0.8,0.0,0.6,0.0],[0.6,0.0,0.0,0.8],"
                        "[0.5,0.5,0.5,0.5],[0.0,1.0,0.0,0.0],[0.8,0.0,0.0,-0.6],[0.6,0.8,0.0,0.0]]")
        m = 4 * math.pi / 3
        material = MATERIAL.format(young=1e6, e=0.5, mu=0.5) + \
            f'[adhesion]\nmodel="constant"\npull_off_force={2 * m * 16.2}\n'
        outputs = ("particles.csv", "contacts.csv", "diagnostics.csv", "summary.json")
        results = {}
        for skin in ("0", None, "0.03"):
            name = f"lists-{skin or 'default'}"
            self.run_case(name, ["compact-01.levelset", "elongated-04.levelset", "flat-01.levelset"],
                          ids="[1,2,3,1,2,3,1,2]", positions=positions, velocities=velocities, omega=omega,
                          orientations=orientations, steps=8000, dt=1e-4, gravity="[0.0,0.0,-16.2]",
                          domain="lengths=[8.0,8.0,0.0]\nperiodic_axes=['x','y']\nfloor_offset=0.0",
                          material=material, extra=f"[levelset]\nlist_skin={skin}" if skin else "")
            results[name] = {f: (self.root / name / f).read_bytes() for f in outputs}
        with (self.root / "lists-0" / "contacts.csv").open() as f:
            self.assertGreater(len(list(csv.DictReader(f))), 8)  # a pile with contacts
        self.assertNotIn("node lists", (self.root / "lists-0" / "stdout.txt").read_text())
        for name in ("lists-default", "lists-0.03"):
            used = re.search(r"node lists: built (\d+), kept (\d+)", (self.root / name / "stdout.txt").read_text())
            self.assertIsNotNone(used, name)
            self.assertGreater(int(used.group(1)), 0)            # lists were built ...
            self.assertGreater(int(used.group(2)), int(used.group(1)))   # ... and mostly reused
        for name in ("lists-default", "lists-0.03"):
            for f in outputs:
                self.assertEqual(results[name][f], results["lists-0"][f], f"{name} {f}")

    def test_parallel_periodic_sheet(self):
        # Above the cell-search threshold; every body touches the floor,
        # both x and both y neighbours including those across the two seams.
        nx, ny, pitch = 9, 8, 1.998
        n = nx * ny
        expected = set()
        positions = []
        for i in range(n):
            x, y = i % nx, i // nx
            positions.append([pitch * x, pitch * y, 0.999])
            expected.add((i + 1, 0))
            for j in (y * nx + (x + 1) % nx, ((y + 1) % ny) * nx + x):
                expected.add(tuple(sorted((i + 1, j + 1))))
        case = dict(positions=positions, velocities=[[0.03, -0.01, 0.0]] * n, omega=[[0.0, 0.1, 0.03]] * n,
                    steps=8, dt=1e-5, domain=f"lengths=[{pitch*nx},{pitch*ny},0.0]\n"
                    "periodic_axes=['x','y']\nfloor_offset=0.0", material=MATERIAL.format(young=1e5, e=0.5, mu=0.5),
                    extra='[checkpoint]\nfile="state.bin"')
        for threads in (1, 4):
            name = f"sheet-{threads}"
            self.run_case(name, ["sphere.levelset"], threads=threads, **case)
            with (self.root / name / "contacts.csv").open() as stream:
                pairs = [(int(row["i"]), int(row["j"])) for row in csv.DictReader(stream)]
            self.assertEqual(pairs, sorted(expected))
        for artifact in ("particles.csv", "contacts.csv", "summary.json", "diagnostics.csv", "state.bin"):
            self.assertEqual((self.root / "sheet-1" / artifact).read_bytes(),
                             (self.root / "sheet-4" / artifact).read_bytes(), artifact)

    def test_checkpoint_preserves_contact_patches(self):
        shapes = ["sphere.levelset"]
        case = dict(positions="[[0.0,0.0,0.998]]", velocities="[[0.05,0.0,-0.03]]",
                    omega="[[0.1,0.0,0.4]]", dt=1e-5, domain="floor_offset=0.0",
                    material=MATERIAL.format(young=1e5, e=0.5, mu=0.5))
        checkpoint = '[checkpoint]\nfile="state.bin"\ninterval=10\n'
        self.run_case("restart-full", shapes, steps=160, extra=checkpoint, **case)
        self.run_case("restart-partial", shapes, steps=73, extra=checkpoint, **case)
        rows = (self.root / "restart-partial/contacts.csv").read_text().splitlines()
        self.assertGreater(len(rows), 1, "split while a contact patch is active")
        self.run_case("restart-continued", shapes, steps=160,
                      extra=checkpoint + 'restart="../restart-partial/state.bin"\n', **case)
        for artifact in ("particles.csv", "contacts.csv", "summary.json", "state.bin"):
            self.assertEqual((self.root / "restart-full" / artifact).read_bytes(),
                             (self.root / "restart-continued" / artifact).read_bytes(), artifact)

    # --- rejected settings ---
    def test_rejections(self):
        pair = dict(positions="[[0.0,0.0,3.0],[3.0,0.0,3.0]]", velocities="[[0.0,0.0,0.0],[0.0,0.0,0.0]]",
                    omega="[[0.0,0.0,0.0],[0.0,0.0,0.0]]", steps=1, dt=1e-5)
        one = dict(positions="[[0.0,0.0,3.0]]", velocities="[[0.0,0.0,0.0]]", omega="[[0.0,0.0,0.0]]",
                   steps=1, dt=1e-5)
        out = self.run_case("mixed", ["sphere.levelset", "sphere.clump"], ids="[1,2]", success=False, **pair)
        self.assertIn("Do not mix", out)
        out = self.run_case("merge", ["sphere.levelset"], success=False,
                            material=MATERIAL.format(young=1e5, e=0.5, mu=0.5)
                            + '[adhesion]\nmodel="constant"\npull_off_force=1.0\nclump_merge_ratio=0.3\n', **one)
        self.assertIn("levelset.patch_ratio", out)
        out = self.run_case("ls-on-clump", ["sphere.clump"], success=False, extra="[levelset]\npatch_ratio=0.3",
                            **one)
        self.assertIn("requires level-set", out)
        out = self.run_case("ls-bad", ["sphere.levelset"], success=False, extra="[levelset]\nsearch_margin=-1",
                            **one)
        self.assertIn("positive", out)
        out = self.run_case("ls-skin", ["sphere.levelset"], success=False, extra="[levelset]\nlist_skin=-0.01",
                            **one)
        self.assertIn("zero or positive", out)
        data = (self.root / "sphere.levelset").read_bytes()
        (self.root / "short.levelset").write_bytes(data[:len(data) // 2])
        out = self.run_case("short", ["short.levelset"], success=False, **one)
        self.assertIn("Malformed", out)


if __name__ == "__main__":
    unittest.main()
