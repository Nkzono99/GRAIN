#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Write a reproducible GRAIN performance input to stdout. See docs/records/2026-12-15-cad-speed.md."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from grain_dem.levelset import read


def rotation(q):
    w, x, y, z = np.asarray(q) / np.linalg.norm(q)
    return np.array([[1-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)],
                     [2*(x*y+w*z), 1-2*(x*x+z*z), 2*(y*z-w*x)],
                     [2*(x*z-w*y), 2*(y*z+w*x), 1-2*(x*x+y*y)]])


def make(shapes, case, steps):
    with Path(__file__).with_name("patch.csv").open() as f:
        rows = list(csv.DictReader(f))
    names = sorted(r["model"] for r in rows)
    files = [str((shapes / (name + ".levelset")).resolve(strict=True)) for name in names]
    ids = [names.index(r["model"]) + 1 for r in rows]

    def vectors(fields):
        return np.array([[float(r[k]) for k in fields.split()] for r in rows])

    xyz = vectors("x y z")
    q = vectors("qw qx qy qz")
    length = 10.2
    grouser = case == "grouser4500"
    dimensional = grouser or case.startswith("wheel")
    dense = case == "dense4500"
    if case.startswith("wheel") or dense:
        # Locate the highest sampled point for the downward-facing plate.
        top, bottom = [], []
        for j, center, orientation in zip(ids, xyz, q):
            nodes = read(files[j-1])["nodes"] @ rotation(orientation).T + center
            top.append(nodes[nodes[:, 2].argmax()])
            bottom.append(nodes[:, 2].min())
        top = np.array(top)
    if grouser:
        # A full-width plate over a single layer. The 90 grains in column
        # 24 are compact-01. Align the plate with their highest sampled node.
        nx, ny, length, radius = 50, 90, 4.0, 1e-4
        top, bottom = [], []
        for path in files:
            shape = read(path)
            if shape["bound"] >= length / 2:
                raise ValueError("grain exceeds the spacing of the test layer")
            nodes = shape["nodes"]
            top.append(nodes[nodes[:, 2].argmax()])
            bottom.append(nodes[:, 2].min())
        x, y = np.arange(nx * ny) % nx, np.arange(nx * ny) // nx
        index = x % len(files)
        positions = np.column_stack(((x + 0.5) * length, (y + 0.5) * length, 0.001 - np.array(bottom)[index]))
        column = 24
        apex = positions[column] + top[index[column]]
        wheel_center = [float(apex[0] * radius), ny * length * radius / 2, float((apex[2] + 33) * radius)]
        particles = {"shape_files": files, "shape_ids": (index + 1).tolist(), "positions": (positions * radius).tolist()}
    elif dimensional:
        # Keep the narrow strip and separate the patches vertically. Start
        # with zero velocities for this short, rapidly unloading test.
        dz = float(top[:, 2].max() - min(bottom) + 0.025)
        nx, ny = 10, 1
        n = 240 if case == "wheel240" else 4500
        tiles, index = divmod(np.arange(n), len(rows))
        shift = np.column_stack((tiles % nx * length, np.zeros(n), tiles // nx * dz))
        high = top[index] + shift
        apex = high[high[:, 2].argmax()]
        radius = 1e-4
        wheel_center = (np.array([apex[0], apex[1], apex[2] + 33 - 0.003]) * radius).tolist()
    else:
        # Tile in the horizontal plane so every patch is supported by
        # the floor. Preserve the velocities and scaled units of the fixture.
        nx, ny = {"bed120": (5, 1), "bed960": (10, 4), "dense4500": (24, 8)}[case]
        n = 4500 if dense else nx * ny * len(rows)
        index = np.tile(np.arange(len(rows)), nx * ny)[:n]
        offsets = [[x * length, y * length, 0] for x in range(nx) for y in range(ny)]
        shift = np.repeat(offsets, len(rows), axis=0)[:n]
        radius = 1.0
        if dense:
            apex = top[top[:, 2].argmax()]
            wheel_center = [float(apex[0]), float(apex[1] + 3 * length), float(apex[2] + 33 - 0.003)]

    if not grouser:
        particles = {"shape_files": files, "shape_ids": np.array(ids)[index].tolist(),
                     "positions": ((xyz[index] + shift) * radius).tolist(),
                     "orientations": q[index].tolist()}
    particles.update(radius=radius, density=3000.0 if dimensional else 1.0)
    config = {
        "run": {"dt": 1e-6 if dimensional else 2.5e-4, "steps": steps},
        "domain": {"lengths": [nx * length * radius, ny * length * radius, 0.0],
                   "periodic_axes": ["x", "y"], "floor_offset": 0.0,
                   "gravity": [0.0, 0.0, -1.62 if dimensional else -16.2]},
        "particles": particles,
        "material": {"young_modulus": 1e7 if dimensional else 1e6, "poisson_ratio": 0.25},
        "contact": {"normal": "hertz", "restitution": 0.5, "friction": 0.5},
        "output": {"particles_file": "particles.csv", "summary_file": "summary.json",
                   "diagnostics_file": "diagnostics.csv", "contacts_file": "contacts.csv"},
        "checkpoint": {"file": "state.bin"},
    }
    if dimensional:
        if grouser:
            config["contact"]["tangential"] = "mindlin"
        config["wheel"] = dict(radius=0.003, width=0.0 if grouser else 0.0002, center=wheel_center,
                               speed=0.05, slip=0.2,
                               ramp_time=1e-3, vertical="load", load=1e-3, mass=1e-5, grousers=12,
                               grouser_height=0.0003, grouser_thickness=0.0001, initial_angle=0.0)
    else:
        config["particles"].update(velocities=vectors("vx vy vz")[index].tolist(),
                                   angular_velocities=vectors("wx wy wz")[index].tolist())
        config["adhesion"] = dict(model="constant", pull_off_force=2.0)
    if dense:
        config["wheel"] = dict(radius=30.0, width=7 * length, center=wheel_center, speed=2.0, slip=0.2,
                               ramp_time=0.01, vertical="load", load=500.0, mass=30.0, grousers=12,
                               grouser_height=3.0, grouser_thickness=1.0, initial_angle=0.0)
    if "wheel" in config:
        config["output"].update(wheel_file="wheel.csv", wheel_interval=5)
    return config


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shapes", type=Path, help="Directory created by grain models levelset all")
    parser.add_argument("case", choices=("bed120", "bed960", "wheel240", "wheel4500", "dense4500", "grouser4500"))
    parser.add_argument("--steps", type=int, required=True)
    args = parser.parse_args()
    for section, values in make(args.shapes, args.case, args.steps).items():
        print(f"[{section}]")
        for key, value in values.items():
            print(f"{key} = {json.dumps(value, ensure_ascii=False, allow_nan=False)}")
