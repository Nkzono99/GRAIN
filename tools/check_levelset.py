#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Native level-set body checks; run on a compute node.

    check_levelset.py GRAIN_SIM SHAPES_DIR [unittest options]

SHAPES_DIR holds GRAINLS1 files of the bundled models (``grain models levelset all --output DIR``);
compact-01, elongated-04, flat-01 and flat-06 are used. The level-set sphere is built here (numpy only).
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
from grain_dem import levelset, regolith  # noqa: E402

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
                 gravity="[0.0,0.0,-1.62]", domain="", material="", extra="", success=True, threads=None, wheel_interval=2):
        directory = self.root / name
        directory.mkdir()
        files = ",".join(f'"../{s}"' for s in shapes)
        wheel_output = f'wheel_file="wheel.csv"\nwheel_interval={wheel_interval}' if "[wheel]" in extra else ""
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
{wheel_output}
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

    # --- moving analytic walls against interpolated grain surfaces ---
    @staticmethod
    def table(path):
        with path.open() as stream:
            return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]

    def wheel_case(self, name, position, *, shape="sphere.levelset", center=(20.0, 6.0, 10.0), wheel="",
                   steps=50, width=4.0, speed=0.2, spin=0.35, extra="", length=40.0, e=0.5, mu=0.5, **kwargs):
        drive = ""
        if wheel is not None:
            drive = (f'[wheel]\nradius=4.0\nwidth={width}\ncenter={list(center)}\nspeed={speed}\n'
                     f'angular_velocity={spin}\n{wheel}\n')
        return self.run_case(name, [shape], positions=[position], velocities="[[0.0,0.0,0.0]]",
                             omega="[[0.0,0.0,0.0]]", steps=steps, dt=1e-5, gravity="[0.0,0.0,0.0]",
                             domain=f"lengths=[{length},12.0,0.0]\nperiodic_axes=['x','y']",
                             material=MATERIAL.format(young=1e5, e=e, mu=mu),
                             extra=drive + extra, **kwargs)

    PLATES = "grousers=4\ngrouser_height=1.0\ngrouser_thickness=0.8\n"

    def test_wheel_example_lands_and_drives(self):
        source = (Path(__file__).resolve().parents[1] / "examples/wheel-levelset.toml").read_text()
        reference = self.root / "example-full-search"
        for directory, threads, extra in ((reference, 1, "\n[levelset]\nlist_skin = 0.0\n"),
                                           (self.root / "example", 2, "")):
            directory.mkdir()
            (directory / "shapes").symlink_to(SHAPES, target_is_directory=True)
            (directory / "grain.toml").write_text(source + extra)
            result = subprocess.run([EXE, "grain.toml"], cwd=directory, capture_output=True, text=True,
                                    env=dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE"))
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("dropped for leaving a distance grid: 0", result.stdout)
            self.assertIn("found late (force from an offset): 0,", result.stdout)
            rows = self.table(directory / "wheel.csv")
            self.assertEqual(rows[0]["contacts"], 0)
            self.assertTrue(any(r["contacts"] and r["omega_rad_s"] > 0 and r["fz_n"] > 0 for r in rows))
            self.assertTrue((directory / "state.bin").is_file())
        # The two checkpoint signatures differ by the explicit list_skin setting.
        for name in ("particles.csv", "particles.csv.shapes.csv", "contacts.csv", "wheel.csv",
                     "summary.json", "diagnostics.csv"):
            self.assertEqual((reference / name).read_bytes(), (self.root / "example" / name).read_bytes(), name)

    def test_wheel_minima_on_flat_grain(self):
        # Two frozen poses from the flat-06 impact. Independent minimization
        # of the spline on the rim finds one or two distinct minima. Stopping
        # after 30 iterations counted unfinished searches as extra contacts.
        shape = levelset.read(SHAPES / "flat-06.levelset")
        v, f = levelset.read_obj(regolith.resources().joinpath("flat-06", "particle_unit.obj"))
        shape["spacing"] = 0.0125
        shape["nodes"], _ = levelset.surface_nodes(v, f, shape["spacing"])
        levelset.write(self.root / "ridge.levelset", shape)
        poses = [
            ([0.999999007611947, -0.0002420146446515, -0.0013877379832774, 1.96805111860e-5],
             [19.907825512688, 6.032606787287, 13.824080097530],
             [[19.87632365, 6.03469014, 3.82412972]]),
            ([0.999998792027349, -0.0002761091357467, -0.0015294812061415, 1.98702861307e-5],
             [19.908372215975, 6.032588389598, 13.823088530032],
             [[19.87615874, 6.03472231, 3.82314042], [19.89851158, 5.98081178, 3.82309339]]),
        ]
        for q, centre, minima in poses:
            name = f"ridge-{len(minima)}"
            self.run_case(name, ["ridge.levelset"], positions=[[20.0, 6.0, 3.0]], orientations=[q],
                          velocities=[[0.0, 0.0, 0.0]], omega=[[0.0, 0.0, 0.0]], steps=0, dt=1e-5,
                          gravity="[0.0,0.0,0.0]", material=MATERIAL.format(young=1e5, e=1., mu=0.),
                          domain='lengths=[40.0,12.0,0.0]\nperiodic_axes=["x","y"]',
                          extra=f'[wheel]\nradius=10.0\nwidth=6.0\ncenter={centre}\nspeed=0.0\nslip=0.0\nvertical="fixed"')
            contacts = self.table(self.root / name / "contacts.csv")
            self.assertEqual(len(contacts), len(minima), name)
            self.assertTrue(all(p["j"] == -1 for p in contacts))
            xyz = sorted([p[k] for k in ("x_m", "y_m", "z_m")] for p in contacts)
            np.testing.assert_allclose(xyz, minima, atol=1e-5, rtol=0)

    def test_wheel_rim_sides_edges_and_plates(self):
        # Each centre is 0.995 from the closest part. Use the one-bead
        # analytic solution as an independent check of projection and motion.
        corner_z = 10 - math.sqrt(4.995**2 - 1.395**2)
        for name, pos, width, wheel, parts in [
                ("rim", [20.0, 6.0, 5.005], 0.0, "", [-1]),
                ("side", [21.0, 8.995, 10.0], 4.0, "", [-1]),
                ("edge", [20.0, 8.597, 5.204], 4.0, "", [-1]),
                ("tip", [20.0, 6.0, 4.005], 4.0, self.PLATES, [-2]),
                ("tip-edge", [20.0, 8.597, 4.204], 4.0, self.PLATES, [-2]),
                ("corner", [21.395, 6.0, corner_z], 4.0, self.PLATES, [-1, -2])]:
            with self.subTest(name=name):
                a = self.wheel_case(name + "-bead", pos, width=width, wheel=wheel, shape="sphere.clump")
                b = self.wheel_case(name + "-ls", pos, width=width, wheel=wheel)
                self.assertStatesClose(a, b, rel=2e-6)
                contacts = self.table(self.root / (name + "-ls") / "contacts.csv")
                self.assertEqual([r["j"] for r in contacts], parts)
                for pa, pb in zip(self.table(self.root / (name + "-bead") / "wheel.csv"),
                                  self.table(self.root / (name + "-ls") / "wheel.csv")):
                    self.assertEqual(pa["contacts"], len(parts))
                    self.assertEqual(pb["contacts"], len(parts))
                    for key in ("fx_n", "fy_n", "fz_n", "torque_x_n_m", "torque_y_n_m", "torque_z_n_m"):
                        self.assertAlmostEqual(pa[key], pb[key], delta=2e-3, msg=f"{name} {key}")
                self.assertNoLateContacts(name + "-ls")

    def plate_center(self):
        # Place the downward-facing plate over the top of a measured grain.
        nodes = self.body_frame("compact-01")["nodes"]
        x, y, z = (float(v) for v in nodes[nodes[:, 2].argmax()])
        return [20 + x, 6 + y, 3 + z + 5 - 0.01]

    def test_wheel_impulse_balance(self):
        # Without damping or friction the two kicks use the endpoint forces
        # in wheel.csv. Compare their impulses with the grain's momenta.
        center = self.plate_center()
        state = self.wheel_case("impulse", [20.0, 6.0, 3.0], center=center, shape="compact-01.levelset",
                                wheel=self.PLATES, speed=0.0, spin=0.0, e=1.0, mu=0.0, steps=10, wheel_interval=1)
        linear, angular, _ = self.momenta(state, ["compact-01"])
        rows = self.table(self.root / "impulse/wheel.csv")
        self.assertEqual(len(rows), 11)
        self.assertGreater(np.linalg.norm(linear), 1e-6)
        for row in rows:
            dt = 0.5e-5 if row["step"] in (0, 10) else 1e-5
            f = np.array([row[f"f{axis}_n"] for axis in "xyz"])
            torque = np.array([row[f"torque_{axis}_n_m"] for axis in "xyz"])
            linear += dt * f
            angular += dt * (torque + np.cross(center, f))
        np.testing.assert_allclose(linear, 0, atol=1e-12)
        np.testing.assert_allclose(angular, 0, atol=1e-12)

    def test_wheel_irregular_body_reaction_and_list(self):
        center = self.plate_center()
        extra = '[adhesion]\nmodel="constant"\npull_off_force=1.0\n'
        for skin in (0, 0.01):
            name = f"plate-{skin}"
            self.wheel_case(name, [20.0, 6.0, 3.0], center=center, shape="compact-01.levelset",
                            wheel=self.PLATES + "adhesion=true", steps=800,
                            extra=extra + f"[levelset]\nlist_skin={skin}\n")
        for artifact in ("particles.csv", "contacts.csv", "wheel.csv", "summary.json", "diagnostics.csv"):
            self.assertEqual((self.root / "plate-0" / artifact).read_bytes(),
                             (self.root / "plate-0.01" / artifact).read_bytes(), artifact)
        used = re.search(r"node lists: built (\d+), kept (\d+)", (self.root / "plate-0.01/stdout.txt").read_text())
        self.assertIsNotNone(used)
        self.assertGreater(int(used.group(1)), 1)
        self.assertGreater(int(used.group(2)), int(used.group(1)))
        last = self.table(self.root / "plate-0.01/wheel.csv")[-1]
        contacts = self.table(self.root / "plate-0.01/contacts.csv")
        self.assertGreater(last["fz_n"], 1.0)
        self.assertEqual(last["contacts"], len(contacts))
        self.assertTrue(all(p["j"] == -2 for p in contacts))
        reaction, moment = np.zeros(3), np.zeros(3)
        for p in contacts:
            lever = np.array([p[f"{a}_m"] - last[f"{a}_m"] for a in "xyz"])
            force = np.array([p["fn_n"] * p[f"n{a}"] + p[f"ft{a}_n"] for a in "xyz"])
            reaction -= force
            moment -= np.cross(lever, force)
        np.testing.assert_allclose(reaction, [last[f"f{a}_n"] for a in "xyz"], atol=1e-11)
        np.testing.assert_allclose(moment, [last[f"torque_{a}_n_m"] for a in "xyz"], atol=1e-11)

    def test_rotating_grouser_enters_contact(self):
        # The centre separation is fixed before first contact. The initially
        # empty list must be invalidated by rotation of the plate alone.
        for skin in (0, 0.01, 0.04):
            name = f"sweep-{skin}"
            self.wheel_case(name, [20.0, 6.0, 3.0], center=self.plate_center(), shape="compact-01.levelset",
                            speed=0.0, spin=10.0, wheel=self.PLATES + "initial_angle=-0.22", steps=2400,
                            extra=f"[levelset]\nlist_skin={skin}\n")
            rows = self.table(self.root / name / "wheel.csv")
            self.assertEqual(rows[0]["contacts"], 0)
            self.assertTrue(any(row["contacts"] > 0 and row["fz_n"] > 0 for row in rows))
            if skin:
                for filename in ("particles.csv", "contacts.csv", "wheel.csv", "summary.json", "diagnostics.csv"):
                    self.assertEqual((self.root / "sweep-0" / filename).read_bytes(),
                                     (self.root / name / filename).read_bytes(), filename)

    def test_wheel_load_crossing_and_restart(self):
        pos = [0.001, 6.0, 5.005]
        load = 'vertical="load"\nload=25.0\nmass=10.0'
        params = dict(center=[39.999, 6.0, 10.0], speed=0.8, wheel=load)
        checkpoint = '[checkpoint]\nfile="state.bin"\n'
        restart = checkpoint + 'restart="../drive-part/state.bin"\n'
        full = self.wheel_case("drive", pos, steps=304, extra=checkpoint, **params)
        bead = self.wheel_case("drive-bead", pos, shape="sphere.clump", steps=304, **params)
        self.assertStatesClose(full, bead, rel=1e-5)
        self.wheel_case("drive-part", pos, steps=73, extra=checkpoint, **params)
        self.wheel_case("drive-resume", pos, steps=304, extra=restart, **params)
        for artifact in ("particles.csv", "contacts.csv", "summary.json", "state.bin"):
            self.assertEqual((self.root / "drive" / artifact).read_bytes(),
                             (self.root / "drive-resume" / artifact).read_bytes(), artifact)
        series = self.table(self.root / "drive/wheel.csv")
        self.assertEqual(series, self.table(self.root / "drive-part/wheel.csv") +
                         self.table(self.root / "drive-resume/wheel.csv"))
        self.assertLess(series[-1]["x_m"], 0.01)
        center_z = params["center"][2]
        self.assertNotEqual(series[-1]["z_m"], center_z)
        self.assertEqual(series[0]["z_m"], center_z)
        self.assertTrue(all(row["contacts"] == 1 for row in series))
        self.assertNoLateContacts("drive")
        out = self.wheel_case("drive-missing", pos, steps=304, wheel=None, extra=restart, success=False)
        self.assertIn("checkpoint", out)
        out = self.wheel_case("drive-changed", pos, steps=304, spin=0.5, extra=restart, success=False, **params)
        self.assertIn("[wheel] settings differ", out)

    def test_wheel_on_periodic_sheet(self):
        # Force rows here include a floor, two seams of body contacts and
        # three moving plate contacts. Split during a wheel output window
        # and resume on a different number of threads.
        pitch = 1.998
        lx, ly = 9 * pitch, 8 * pitch
        positions = [[pitch * (i % 9), pitch * (i // 9), 0.999] for i in range(72)]
        case = dict(positions=positions, velocities=[[0.03, -0.01, 0.0]] * 72, omega=[[0.0, 0.1, 0.03]] * 72,
                    dt=1e-5, domain=f"lengths=[{lx},{ly},0.0]\nperiodic_axes=['x','y']\nfloor_offset=0.0",
                    material=MATERIAL.format(young=1e5, e=0.5, mu=0.5), wheel_interval=5)
        extra = (f'[wheel]\nradius=4.0\nwidth=4.0\ncenter=[{lx-0.0001},0.0,6.994]\n'
                 f'speed=0.8\nangular_velocity=0.35\n{self.PLATES}[checkpoint]\nfile="state.bin"\n')
        for name, steps, threads, restart in (("parallel", 40, 4, ""), ("prefix", 17, 1, ""),
                                             ("suffix", 40, 3, 'restart="../prefix/state.bin"')):
            self.run_case(name, ["sphere.levelset"], steps=steps, threads=threads, extra=extra + restart, **case)
        for filename in ("particles.csv", "contacts.csv", "summary.json", "state.bin"):
            self.assertEqual((self.root / "parallel" / filename).read_bytes(),
                             (self.root / "suffix" / filename).read_bytes(), filename)
        rows = self.table(self.root / "parallel/wheel.csv")
        self.assertEqual(rows, self.table(self.root / "prefix/wheel.csv") + self.table(self.root / "suffix/wheel.csv"))
        self.assertEqual(len(rows), 9)
        self.assertTrue(all(r["contacts"] == 3 for r in rows))
        self.assertLess(rows[-1]["x_m"], 0.001)
        self.assertNoLateContacts("parallel")
        # The sample at placement stands alone. Subsequent averages must
        # include all five end-of-step reactions, even across the restart.
        self.run_case("every-step", ["sphere.levelset"], steps=40, threads=2, extra=extra,
                      **dict(case, wheel_interval=1))
        samples = self.table(self.root / "every-step/wheel.csv")
        self.assertEqual([r["step"] for r in samples], list(range(41)))
        means = {k: k.replace("_mean_", "_") for k in rows[0] if "_mean_" in k}
        self.assertEqual(len(means), 6)
        for step, row in zip(range(0, 41, 5), rows):
            window = samples[max(0, step - 4):step + 1]
            for mean, value in means.items():
                self.assertEqual(row[value], samples[step][value])
                expected = math.fsum(s[value] for s in window) / len(window)
                self.assertAlmostEqual(row[mean], expected, delta=1e-12 * max(1, abs(expected)))

    def test_wheel_search_margin(self):
        # Leave a gap in the surface samples at both poles. Both the floor
        # and rim overlap the analytic sphere by 0.005. Only a wide search
        # can reach a seed on either side of this deliberately sparse grid.
        shape = levelset.sphere()
        shape["nodes"] = shape["nodes"][np.abs(shape["nodes"][:, 2]) < 0.96]
        levelset.write(self.root / "trimmed.levelset", shape)
        for label, bed, wheel, expected in (
                ("narrow", 0.02, "", []),
                ("wide", 0.05, "", [-1, 0]),
                ("rim", 0.02, "levelset_search_margin=0.05", [-1]),
                ("floor", 0.05, "levelset_search_margin=0.02", [0])):
            name = "margin-" + label
            self.run_case(name, ["trimmed.levelset"], positions=[[20.0, 6.0, 0.995]],
                          velocities=[[0.0, 0.0, 0.0]], omega=[[0.0, 0.0, 0.0]], steps=0, dt=1e-5,
                          gravity="[0.0,0.0,0.0]", material=MATERIAL.format(young=1e5, e=1., mu=0.),
                          domain="lengths=[40.0,12.0,0.0]\nperiodic_axes=['x','y']\nfloor_offset=0.0",
                          extra=f"[levelset]\nsearch_margin={bed}\n[wheel]\nradius=4.0\nwidth=4.0\n"
                                f"center=[20.0,6.0,5.99]\nspeed=0.0\nslip=0.0\n{wheel}")
            contacts = self.table(self.root / name / "contacts.csv")
            self.assertEqual(sorted(r["j"] for r in contacts), expected, label)

        pos = [20.0, 6.0, 5.005]
        override = "levelset_search_margin=0.05"
        for label, shape, setting in (("clump", "sphere.clump", override),
                                      ("zero", "sphere.levelset", "levelset_search_margin=0.0"),
                                      ("large", "sphere.levelset", "levelset_search_margin=0.51")):
            out = self.wheel_case("margin-" + label, pos, shape=shape, wheel=setting, success=False)
            self.assertIn("wheel.levelset_search_margin", out)

    def test_wheel_placement_and_adhesion_switch(self):
        pos = [20.0, 6.0, 5.005]
        checkpoint = '[checkpoint]\nfile="state.bin"\n'
        self.wheel_case("bare", pos, wheel=None, steps=5, extra=checkpoint)
        adhesion = '[adhesion]\nmodel="constant"\npull_off_force=2.0\n'
        self.wheel_case("placed", pos, steps=10, extra='[checkpoint]\nrestart="../bare/state.bin"')
        # The override belongs to the wheel signature. It can be added with
        # a new wheel but is fixed once its contact history has been saved.
        self.wheel_case("placed-wide", pos, steps=10, wheel="levelset_search_margin=0.05",
                        extra=checkpoint + 'restart="../bare/state.bin"')
        out = self.wheel_case("placed-change", pos, steps=11, wheel="levelset_search_margin=0.03",
                              extra='[checkpoint]\nrestart="../placed-wide/state.bin"', success=False)
        self.assertIn("[wheel] settings differ", out)
        self.wheel_case("sticky", pos, steps=5, wheel="adhesion=true", extra=adhesion)
        self.wheel_case("dry", pos, steps=5, wheel="adhesion=false", extra=adhesion)
        start = [self.table(self.root / name / "wheel.csv")[0] for name in ("placed", "sticky", "dry")]
        self.assertEqual(start[0]["step"], 5)
        self.assertGreater(start[0]["fz_n"], 2.0)
        self.assertEqual(start[0]["fz_n"], start[2]["fz_n"])
        self.assertAlmostEqual(start[2]["fz_n"] - start[1]["fz_n"], 2.0, delta=1e-9)
        out = self.wheel_case("wheel-centre", [20.0, 6.0, 10.0], success=False)
        self.assertIn("inside the wheel", out)
        out = self.wheel_case("wheel-size", pos, length=12.1, shape="elongated-04.levelset", success=False)
        self.assertIn("bounding radii", out)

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
        shape = levelset.read(self.root / "sphere.levelset")
        shape["spacing"] = 0
        levelset.write(self.root / "spacing.levelset", shape)
        out = self.run_case("spacing", ["spacing.levelset"], success=False, **one)
        self.assertIn("spacing", out)
        data = (self.root / "sphere.levelset").read_bytes()
        (self.root / "short.levelset").write_bytes(data[:len(data) // 2])
        out = self.run_case("short", ["short.levelset"], success=False, **one)
        self.assertIn("Malformed", out)


if __name__ == "__main__":
    unittest.main()
