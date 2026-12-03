#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Repeat a saved packing with denser snapshots and verify the original result.

Run on a compute node. Only output/checkpoint settings and the separate zero-step
initial-state export change; all physical settings are copied from the reference.
"""

import argparse
import csv
from copy import deepcopy
import hashlib
import json
from pathlib import Path

from grain_dem.io import run_file
import subprocess
import time
import tomllib

from grain_dem.export import dumps_toml


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compare_particle_columns(reference, replay):
    """Compare every recorded column exactly; allow only added orientation columns.

    Old CSVs cannot verify orientation. Their existing numbers must still match
    as written, without float tolerances or dropping any reference columns.
    """
    with reference.open(newline="") as stream:
        reader = csv.DictReader(stream)
        columns = reader.fieldnames or []
        before = list(reader)
    with replay.open(newline="") as stream:
        reader = csv.DictReader(stream)
        new_columns = reader.fieldnames or []
        after = list(reader)
    legacy = 'id,x,y,z,r,vx,vy,vz,wx,wy,wz'.split(',')
    oriented = legacy + ['qw', 'qx', 'qy', 'qz']
    charged = oriented + ['charge_c', 'donor_sites', 'acceptor_sites']
    if (columns not in (legacy, oriented, charged) or new_columns not in (columns, oriented, charged)
            or not set(columns) <= set(new_columns)):
        return False
    return bool(before) and len(before) == len(after) and all(
        all(a[k] == b[k] for k in columns) for a, b in zip(before, after))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path, help="new directory for the replay and snapshots")
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--snapshot-interval", type=int, default=5000)
    args = parser.parse_args()
    if args.snapshot_interval < 1:
        parser.error("snapshot-interval must be positive")
    reference, output, executable = (p.resolve() for p in (args.reference, args.output, args.executable))
    source = run_file(reference, "grain.toml")
    config = tomllib.loads(source.read_text())
    if "deposition" not in config:
        parser.error("the reference must be a generated deposition case")
    if output.exists():
        parser.error("output already exists; choose a new directory to preserve previous results")
    output.mkdir(parents=True)
    (output / "snapshots").mkdir()
    config.pop("checkpoint", None)
    initial = deepcopy(config)
    initial["run"]["steps"] = 0
    initial["output"] = {"particles_file": "initial.csv"}
    (output / "initial.toml").write_text(dumps_toml(initial))
    config["output"] = {
        "particles_file": "particles.csv", "contacts_file": "contacts.csv",
        "summary_file": "summary.json", "diagnostics_file": "diagnostics.csv",
        "snapshot_prefix": "snapshots/snapshot-", "snapshot_interval": args.snapshot_interval,
    }
    (output / "grain.toml").write_text(dumps_toml(config))
    start = time.monotonic()
    for name in ("initial", "grain"):
        with (output / f"{name}.log").open("w") as stream:
            subprocess.run([str(executable), str(output / f"{name}.toml")],
                           stdout=stream, stderr=subprocess.STDOUT, check=True)
    files = ("particles.csv", "contacts.csv", "summary.json", "diagnostics.csv")
    equality = {name: (output / name).read_bytes() == (reference / name).read_bytes() for name in files}
    recorded_columns_equal = compare_particle_columns(reference / 'particles.csv', output / 'particles.csv')
    report = {
        "reference": str(reference), "reference_input_sha256": sha256(source),
        "replay_input_sha256": sha256(output / "grain.toml"),
        "executable": str(executable), "executable_sha256": sha256(executable),
        "snapshot_interval_steps": args.snapshot_interval,
        "snapshot_interval_s": args.snapshot_interval * config["run"]["dt"],
        "snapshots": len(list((output / "snapshots").glob("snapshot-*.bin"))),
        "byte_identical": equality, "particle_reference_columns_identical": recorded_columns_equal,
        "elapsed_wall_s": time.monotonic() - start,
    }
    (output / "replay-verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2), flush=True)
    if not recorded_columns_equal or not all(equality[name] for name in files if name != 'particles.csv'):
        raise SystemExit("Replay differs from the reference; inspect replay-verification.json before rendering")


if __name__ == "__main__":
    main()
