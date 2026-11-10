#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Check the stage 3/4 delivery against the physical and geometry criteria."""

import argparse
import csv
import json
from pathlib import Path

from grain_dem.io import run_file
import tomllib

import numpy as np

from grain_dem.analysis import domain_from_config, overlap_metrics, statistics
from grain_dem.io import Packing, read_contacts, read_particles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="grain.toml, particles/contacts.csv, summary.json and beach.toml")
    parser.add_argument("--target-fraction", type=float, default=0.48)
    parser.add_argument("--fraction-tolerance", type=float, default=0.02)
    args = parser.parse_args()
    root = args.directory
    config = tomllib.loads(run_file(root, "grain.toml").read_text())
    state = json.loads((root / "summary.json").read_text())
    beach = tomllib.loads((root / "beach.toml").read_text())
    receipt = json.loads((root / "beach.export.json").read_text())
    packing = read_particles(root / "particles.csv")
    contacts = read_contacts(root / "contacts.csv")
    lengths, periodic, floor = domain_from_config(config)
    summary, _ = statistics(packing, lengths, periodic, floor, contacts)
    checks = {}
    checks["particle_count_50_to_100"] = 50 <= len(packing.ids) <= 100
    checks["all_particles_present"] = len(packing.ids) == state["particles"] == config["particles"]["count"]
    checks["converged"] = state["status"] == "converged"
    settings = config["deposition"]
    checks["kinetic_energy"] = state["kinetic_energy_j"] <= settings["kinetic_tolerance"]
    checks["force_and_torque_residual"] = state["force_ratio"] <= settings["force_tolerance"]
    with (root/"diagnostics.csv").open(newline="") as stream:
        diagnostics = list(csv.DictReader(stream))
    quiet = settings.get("quiet_checks", 20)
    checks["consecutive_final_checks"] = len(diagnostics) >= quiet and all(
        int(row["n"]) == len(packing.ids) and int(row["adhesion_active"]) == 1
        and float(row["kinetic_energy_j"]) <= settings["kinetic_tolerance"]
        and float(row["force_ratio"]) <= settings["force_tolerance"]
        and float(row["max_overlap_ratio"]) <= settings["overlap_tolerance"]
        for row in diagnostics[-quiet:])
    checks["diagnostic_final_step"] = bool(diagnostics) and int(diagnostics[-1]["step"]) == state["steps"]
    checks["overlap_below_1e_minus_3"] = summary["max_overlap_ratio"] <= 1e-3
    checks["target_bulk_fraction"] = (summary["bulk_solid_fraction"] is not None
        and abs(summary["bulk_solid_fraction"]-args.target_fraction) <= args.fraction_tolerance)
    checks["contact_count"] = len(contacts["i"]) == state["contacts"]
    index = {pid: i for i, pid in enumerate(packing.ids)}
    consistent = True
    for k, (pid, other) in enumerate(zip(contacts["i"], contacts["j"])):
        i = index[pid]
        if other:
            j = index[other]
            shift = np.array([contacts[axis][k] for axis in ("sx", "sy", "sz")])
            delta = packing.position[j]+shift*lengths-packing.position[i]
            distance = np.linalg.norm(delta)
            overlap = packing.radius[i]+packing.radius[j]-distance
            normal = -delta/distance
        else:
            overlap = packing.radius[i]-(packing.position[i, 2]-floor)
            normal = np.array([0., 0., 1.])
        actual = np.array([contacts[axis][k] for axis in ("nx", "ny", "nz")])
        consistent &= bool(abs(overlap-contacts["overlap"][k]) < 1e-12*packing.radius[i]
                           and np.linalg.norm(actual-normal) < 1e-10)
    checks["contact_geometry_including_images"] = consistent
    spheres = beach["mesh"]["parts"][1:]
    converted = Packing(packing.ids, [s["center"] for s in spheres], [s["radius"] for s in spheres],
                        packing.velocity, packing.omega)
    maximum, _ = overlap_metrics(converted, lengths, periodic, floor)
    checks["export_has_no_overlap"] = maximum == 0
    wrapped = packing.position.copy()
    wrapped[:, :2] %= lengths[:2]
    checks["centers_preserved"] = bool(np.array_equal(converted.position, wrapped))
    checks["uniform_radius_scale"] = bool(np.allclose(converted.radius/packing.radius,
                                                       receipt["radius_scale"], rtol=0, atol=2e-16))
    checks["particle_object_mapping"] = all(p["particle_id"] == int(pid) and p["beach_object_id"] == i+2
        for i, (p, pid) in enumerate(zip(receipt["particles"], packing.ids))) and len(receipt["particles"]) == len(packing.ids)
    checks["periodic2"] = beach["fields"]["boundary"] == "periodic2" and beach["domain"]["periodic_axes"] == ["x", "y"]
    result = {"criteria": {"bulk_fraction_target": args.target_fraction, "bulk_fraction_tolerance": args.fraction_tolerance},
              "checks": checks, "passed": all(checks.values()), "statistics": summary,
              "state": state, "radius_scale": receipt["radius_scale"], "panels": receipt["estimated_panels"]}
    (root / "acceptance.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))
    if not result["passed"]:
        raise SystemExit("Packing acceptance failed: " + ", ".join(k for k, value in checks.items() if not value))


if __name__ == "__main__":
    main()
