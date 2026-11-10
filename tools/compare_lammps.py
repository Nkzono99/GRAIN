#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""V7: independent, bounded cohesionless deposition comparison.

Run on a compute node with GRAIN and the optional LAMMPS Python package.
No LAMMPS code is incorporated into GRAIN. The two seeds are independent
repeats, not fits to the reference packing. Acceptance limits are declared
before running: |delta phi_bulk| <= 0.05 and |delta Z_bulk| <= 1.0.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path

from grain_dem.io import run_file
import subprocess
import tomllib

import numpy as np

from grain_dem.analysis import domain_from_config, pair_geometry, statistics
from grain_dem.export import dumps_toml
from grain_dem.io import Packing, read_particles, read_contacts


def prepare(root, exe, seed, steps, dt):
    directory = root / f"seed-{seed}"
    directory.mkdir(parents=True, exist_ok=True)
    config = {
        "run": {"dt": dt, "steps": steps},
        "domain": {"gravity": [0., 0., -1.62], "lengths": [3.5e-4, 3.5e-4, 0.],
                   "periodic_axes": ["x", "y"], "floor_offset": 0.},
        "particles": {"count": 80, "radius": 3.5e-5, "density": 3000.},
        "material": {"young_modulus": 1e8, "poisson_ratio": 0.25},
        "contact": {"normal": "hertz", "restitution": 0.5, "friction": 0.5,
                    "tangential": "mindlin"},
        "deposition": {"mode": "settle", "seed": seed, "height": 1e-4,
                       "min_steps": steps, "kinetic_tolerance": 1e-20,
                       "force_tolerance": 1e-3, "quiet_checks": 20},
        "output": {"particles_file": "particles.csv", "contacts_file": "contacts.csv",
                   "summary_file": "summary.json", "diagnostics_file": "diagnostics.csv"},
    }
    (directory / "grain.toml").write_text(dumps_toml(config))
    config["run"]["steps"] = 0
    config["output"] = {"particles_file": "initial.csv"}
    initial = directory / "initial.toml"
    initial.write_text(dumps_toml(config))
    with (directory / "initial.log").open("w") as log:
        subprocess.run([exe, str(initial)], stdout=log, stderr=subprocess.STDOUT, check=True)
    return directory


def run_pem(directory, exe):
    with (directory / "grain.log").open("w") as log:
        subprocess.run([exe, str(directory / "grain.toml")], stdout=log, stderr=subprocess.STDOUT, check=True)


def run_lammps(directory):
    from lammps import lammps

    config = tomllib.loads(run_file(directory, "grain.toml").read_text())
    initial = read_particles(directory / "initial.csv")
    dt, steps = config["run"]["dt"], config["run"]["steps"]
    # Exact coefficient conversion, not a fit to trajectories or packing.
    # LAMMPS 22Jul2025's tsuji omits sqrt(2). coeff_restitution uses
    # alpha=-sqrt(5)*log(e)/sqrt(pi^2+log(e)^2) for Hertz, so invert that.
    e = config["contact"]["restitution"]
    alpha = np.sqrt(2)*(1.2728+e*(-4.2783+e*(11.087+e*(-22.348+e*(27.467+e*(-18.022+e*4.8218))))))
    lammps_e = np.exp(-np.pi*alpha/np.sqrt(5-alpha*alpha))
    contact = (f"hertz/material 1e8 {lammps_e:.17g} 0.25 "
               "tangential mindlin_rescale/force NULL 1.0 0.5 damping coeff_restitution limit_damping")
    commands = ["units si", "atom_style sphere", "boundary p p f", "newton off",
                "comm_modify vel yes", "region box block 0 0.00035 0 0.00035 -0.0001 0.01 units box",
                "create_box 1 box"]
    for pid, xyz in zip(initial.ids, initial.position):
        commands.append("create_atoms 1 single " + " ".join(f"{x:.17g}" for x in xyz) + " units box")
        commands.append(f"set atom {pid} diameter 7e-5 density 3000")
    commands += ["pair_style granular", "pair_coeff * * " + contact,
                 "neighbor 1e-5 bin", "neigh_modify delay 0 every 1 check yes",
                 "fix integrate all nve/sphere", "fix grav all gravity 1.62 vector 0 0 -1",
                 "fix floor all wall/gran granular " + contact + " zplane 0 NULL",
                 "compute rotation all erotate/sphere",
                 "thermo_style custom step atoms ke c_rotation", "thermo 10000",
                 f"timestep {dt:.17g}", f"run {steps}",
                 'write_dump all custom ' + str(directory / "lammps.dump") +
                 ' id x y z radius vx vy vz omegax omegay omegaz fx fy fz modify sort id format float %.17g']
    (directory / "lammps.in").write_text("\n".join(commands)+"\n")
    lmp = lammps(cmdargs=["-log", str(directory / "lammps.log"), "-screen", "none"])
    version = lmp.version()
    try:
        for command in commands:
            lmp.command(command)
    finally:
        lmp.close()
    (directory / "reference.json").write_text(json.dumps({"lammps_version": version,
        "alpha": float(alpha), "lammps_coeff_restitution_parameter": float(lammps_e),
        "conversion": "equal Hertz damping prefactors; no empirical calibration"}, indent=2)+"\n")


def compare(directory):
    config = tomllib.loads(run_file(directory, "grain.toml").read_text())
    lengths, periodic, floor = domain_from_config(config)
    pem = read_particles(directory / "particles.csv")
    pem_stats, _ = statistics(pem, lengths, periodic, floor, read_contacts(directory / "contacts.csv"))
    lines = (directory / "lammps.dump").read_text().splitlines()
    header = next(i for i, line in enumerate(lines) if line.startswith("ITEM: ATOMS"))
    data = np.loadtxt(lines[header+1:])
    reference = Packing(data[:, 0].astype(int), data[:, 1:4], data[:, 4], data[:, 5:8], data[:, 8:11])
    fields = {name: [] for name in ("i", "j", "sx", "sy", "sz")}
    for i, _, distance, shifts in pair_geometry(reference, lengths, periodic):
        for offset in np.flatnonzero(distance < reference.radius[i]+reference.radius[i+1:]):
            values = (int(reference.ids[i]), int(reference.ids[i+1+offset]), *shifts[offset])
            for name, value in zip(fields, values):
                fields[name].append(value)
    lmp_stats, _ = statistics(reference, lengths, periodic, floor, fields)
    mass = (4*np.pi/3)*config["particles"]["density"]*reference.radius**3
    inertia = 0.4*mass*reference.radius**2
    lmp_stats["kinetic_energy_j"] = float(np.sum(0.5*mass*np.sum(reference.velocity**2, axis=1)
                                                +0.5*inertia*np.sum(reference.omega**2, axis=1)))
    lmp_stats["force_ratio"] = float(np.max(np.linalg.norm(data[:, 11:14], axis=1)/(mass*1.62)))
    state = json.loads((directory/"summary.json").read_text())
    pem_stats["kinetic_energy_j"] = state["kinetic_energy_j"]
    pem_stats["force_and_torque_ratio"] = state["force_ratio"]
    with (directory / "lammps.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("id", "x", "y", "z", "r", "vx", "vy", "vz", "wx", "wy", "wz"))
        writer.writerows(data[:, :11])
    delta_phi = abs(pem_stats["bulk_solid_fraction"]-lmp_stats["bulk_solid_fraction"])
    delta_z = abs(pem_stats["bulk_coordination"]-lmp_stats["bulk_coordination"])
    result = {"grain": pem_stats, "lammps": lmp_stats, "delta_bulk_fraction": delta_phi,
              "delta_bulk_coordination": delta_z, "limits": {"fraction": 0.05, "coordination": 1.0},
              "passed": delta_phi <= 0.05 and delta_z <= 1.0}
    (directory / "comparison.json").write_text(json.dumps(result, indent=2)+"\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--steps", type=int, default=2000000)
    parser.add_argument("--dt", type=float, default=1e-7)
    parser.add_argument("--seeds", type=int, nargs="+", default=[42, 73])
    parser.add_argument("--phase", choices=("all", "prepare", "pem", "lammps", "compare"), default="all")
    args = parser.parse_args()
    root, exe = args.output.resolve(), str(args.executable.resolve())
    root.mkdir(parents=True, exist_ok=True)
    directories = [root / f"seed-{seed}" for seed in args.seeds]
    if args.phase in ("all", "prepare"):
        directories = [prepare(root, exe, seed, args.steps, args.dt) for seed in args.seeds]
    if args.phase in ("all", "pem"):
        with ThreadPoolExecutor(max_workers=2) as pool:
            list(pool.map(lambda d: run_pem(d, exe), directories))
    if args.phase in ("all", "lammps"):
        for directory in directories:
            run_lammps(directory)
    if args.phase in ("all", "compare"):
        results = {d.name: compare(d) for d in directories}
        (root / "comparison.json").write_text(json.dumps(results, indent=2)+"\n")
        print(json.dumps(results, indent=2))
        if not all(r["passed"] for r in results.values()):
            raise SystemExit("V7 comparison failed")


if __name__ == "__main__":
    main()
