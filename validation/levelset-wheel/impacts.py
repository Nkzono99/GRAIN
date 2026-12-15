#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Measure the first contact of each Apollo grain with a moving rim, plate and plate edge."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory

import numpy as np

from case import rotation
from grain_dem.levelset import read_obj
from grain_dem.regolith import resources


def impact(executable, shape, orientation, apex, geometry, margin, wheel_margin):
    # The initial gap is measured from the mesh, independently of the sampled
    # surface used to seed the contact search. The TOML values are in SI.
    x, y, z = map(float, apex)
    offset = 0.46 if geometry == "edge" else 0.
    extent = 10. if geometry == "rim" else 11.5
    center = [(40 + x + offset)*1e-4, (20 + y)*1e-4, (3 + z + extent + 0.025)*1e-4]
    grousers = "" if geometry == "rim" else "grousers=8\ngrouser_height=1.5e-4\ngrouser_thickness=1e-4"
    override = "" if wheel_margin is None else f"levelset_search_margin={wheel_margin}"
    cfg = f"""[run]
steps=480
dt=1e-6
[domain]
lengths=[0.008,0.004,0.0]
periodic_axes=["x","y"]
gravity=[0.0,0.0,0.0]
[particles]
shape_file={json.dumps(str(shape), ensure_ascii=False)}
radius=1e-4
density=3000.0
positions=[[0.004,0.002,0.0003]]
velocities=[[0.0,0.0,0.05]]
angular_velocities=[[0.0,0.0,0.0]]
orientations=[{orientation}]
[material]
young_modulus=1e7
poisson_ratio=0.25
[contact]
normal="hertz"
tangential="mindlin"
friction=0.5
restitution=0.5
[wheel]
radius=1e-3
width=6e-4
center={center}
speed=0.02
slip=0.2
vertical="fixed"
{grousers}
{override}
[output]
particles_file="particles.csv"
wheel_file="wheel.csv"
wheel_interval=1
"""
    if margin is not None:
        cfg += f"[levelset]\nsearch_margin={margin}\n"
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path / "grain.toml").write_text(cfg)
        run = subprocess.run([executable, "grain.toml"], cwd=tmp, text=True, stdout=subprocess.PIPE,
                             env=dict(os.environ, OMP_NUM_THREADS="1"), check=True)
        with (path / "wheel.csv").open() as f:
            rows = list(csv.DictReader(f))
    contacts = np.array([int(r["contacts"]) for r in rows])
    if [int(r["step"]) for r in rows] != list(range(481)) or contacts[0] or not contacts.any():
        raise ValueError(f"Expected a complete record starting out of contact: {shape}, {orientation}, {geometry}")
    force = np.array([float(r["fz_n"]) for r in rows])
    late = int(re.search(r"found late .*?: (\d+)", run.stdout)[1])
    dropped = int(re.search(r"leaving a distance grid: (\d+)", run.stdout)[1])
    return np.argmax(contacts > 0), force.max(), force.sum()*1e-6, contacts.max(), late, dropped


def series(row, executable, shapes, margin, wheel_margin):
    name = row["model"]
    shape = (shapes / (name + ".levelset")).resolve(strict=True)
    vertices, _ = read_obj(resources().joinpath(name, "particle_unit.obj"))
    results = []
    fixed = [float(row[k]) for k in ("qw", "qx", "qy", "qz")]
    for pose, q in enumerate(([1., 0., 0., 0.], fixed)):
        points = vertices @ rotation(q).T
        apex = points[np.argmax(points[:, 2])]
        for geometry in ("rim", "plate", "edge"):
            results.append((name, pose, geometry, *impact(executable, shape, q, apex, geometry, margin, wheel_margin)))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shapes", type=Path, help="Directory created by grain models levelset all")
    parser.add_argument("executable", type=Path, help="Path to grain-sim")
    parser.add_argument("-j", type=int, default=1, help="Number of simultaneous single-threaded solvers")
    parser.add_argument("--search-margin", type=float, help="Override levelset.search_margin")
    parser.add_argument("--wheel-search-margin", type=float, help="Override only wheel.levelset_search_margin")
    args = parser.parse_args()
    executable = args.executable.resolve(strict=True)
    with Path(__file__).with_name("patch.csv").open() as f:
        models = list(csv.DictReader(f))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("shape", "pose", "geometry", "first_step", "peak_N", "impulse_Ns",
                     "max_contacts", "late", "off_grid"))
    with ThreadPoolExecutor(args.j) as pool:
        for records in pool.map(lambda row: series(row, executable, args.shapes, args.search_margin,
                                                   args.wheel_search_margin), models):
            writer.writerows(records)
