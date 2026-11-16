#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Prepare paired 30-sphere cases with RunHand, run them, and report their cost.

Run/analysis commands belong on a compute node. The source example is unchanged.
Raw trajectories remain in the published work directory; report exports are compact.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path

from grain_dem.io import run_file
import shutil
import subprocess
import sys
import time
import tomllib

ROOT = Path(__file__).resolve().parents[1]
SEEDS = (42, 73, 109)


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def prepare(args):
    args.directory.mkdir(parents=True, exist_ok=True)
    environment = dict(os.environ)
    command = ["runhand"]
    if args.runhand_pythonpath:
        environment["PYTHONPATH"] = str(args.runhand_pythonpath)
        command = [sys.executable, "-m", "runhand"]
    command += ["--workspace", str(ROOT)]

    def rh(*tail):
        completed = subprocess.run(command + list(tail) + ["--json"], env=environment,
                                   check=True, text=True, capture_output=True)
        receipt = json.loads(completed.stdout)
        if not receipt["ok"]:
            raise RuntimeError(receipt)
        return receipt

    rh("storage", "check", str(args.directory), "--publish-mode", "symlink")
    receipts = []
    for seed in SEEDS:
        for mode, amplitude in (("control", 0.0), ("shaken", 3.5e-6)):
            receipt = rh("stage", "create", "--source", str(ROOT / "examples"), "--include", "lunar80.toml")
            tree = Path(receipt["data"]["tree"])
            source = tree / "lunar80.toml"
            text = source.read_text()
            replacements = {
                "# SI units. Reproducible 80-sphere lunar packing; see docs/guide/packing.md.":
                    "# 30 spheres: matched waiting window, with/without pre-adhesion vibration.",
                "count = 80": "count = 30",
                "lengths = [3.5e-4, 3.5e-4, 0.0]": "lengths = [2.4e-4, 2.4e-4, 0.0]",
                "steps = 5000000": "steps = 7000000",
                "seed = 42": f"seed = {seed}",
                "pre_adhesion_kinetic_tolerance = 1e-17":
                    "pre_adhesion_kinetic_tolerance = " + ("1e-17" if args.kinetic_scope == "translation" else "1e-16"),
                'snapshot_prefix = "snapshot-"': 'snapshot_prefix = "snapshots/snapshot-"',
                "snapshot_interval = 100000": "snapshot_interval = 10000",
            }
            for old, new in replacements.items():
                if old not in text:
                    raise ValueError(f"Source example changed: {old}")
                text = text.replace(old, new)
            text = text.replace('[deposition]', f'[deposition]\nkinetic_scope = "{args.kinetic_scope}"')
            text += (f"\n[vibration]\namplitude = [0.0, 0.0, {amplitude:.8g}]\n"
                     "frequency_hz = 150.0\nstart_time = 0.3\ncycles = 15\nramp_cycles = 3\n")
            (tree / "grain.toml").write_text(text)
            source.unlink()
            receipts.append(rh("promote", receipt["data"]["stage"],
                               str(args.directory / f"seed-{seed}-{mode}"), "--publish-mode", "symlink"))
    write_json(args.directory / "publication.json", receipts)
    print(args.directory, flush=True)


def run(args):
    executable = args.executable.resolve()
    write_json(args.directory / "execution.json", {
        "executable": str(executable), "sha256": hashlib.sha256(executable.read_bytes()).hexdigest(),
        "git_head": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"), "workers": args.workers,
        "host": os.uname().nodename, "started_unix": time.time(),
    })
    (args.directory / "implementation.patch").write_bytes(subprocess.check_output(["git", "diff"], cwd=ROOT))
    # Include newly added sources, which are absent from git diff until committed.
    (args.directory / "source").mkdir(exist_ok=True)
    for filename in ("src/grain_vibration.f90", "src/grain_integrator.f90", "src/grain_config.f90", "app/grain.f90",
                     "src/grain_deposition.f90", "src/grain_io.f90"):
        shutil.copy2(ROOT / filename, args.directory / "source" / Path(filename).name)
    environment = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

    def one(path):
        if (path / "resource.json").exists():
            raise FileExistsError(f"Refusing to overwrite a completed attempt: {path}")
        (path / "snapshots").mkdir(exist_ok=True)
        initial = run_file(path, "grain.toml").read_text().replace("steps = 7000000", "steps = 0")
        initial = initial.replace('particles_file = "particles.csv"', 'particles_file = "initial.csv"')
        (path / "initial.toml").write_text(initial)
        subprocess.run([str(executable), str(path / "initial.toml")], check=True,
                       env=environment, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        started = time.monotonic()
        with (path / "grain.log").open("w") as log:
            result = subprocess.run(["/usr/bin/time", "-f", "%e,%U,%S,%M", "-o", str(path / "resource.csv"),
                                     str(executable), str(run_file(path, "grain.toml"))],
                                    stdout=log, stderr=subprocess.STDOUT, env=environment)
        measured = (path / "resource.csv").read_text().splitlines()[-1].split(",")
        record = dict(wall_seconds=float(measured[0]), user_seconds=float(measured[1]),
                      system_seconds=float(measured[2]), max_rss_kib=int(measured[3]),
                      exit_code=result.returncode, controller_seconds=time.monotonic()-started)
        write_json(path / "resource.json", record)
        summary = json.loads((path / "summary.json").read_text()) if (path / "summary.json").exists() else {}
        print(path.name, record, summary, flush=True)
        return result.returncode == 0 and summary.get("status") in ("converged", "geometry_converged")

    paths = [args.directory / f"seed-{seed}-{mode}" for seed in SEEDS for mode in ("control", "shaken")]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(one, paths))
    if not all(results):
        raise SystemExit("Some cases did not converge; retain and inspect all outputs.")


def analyse(args):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from grain_dem.analysis import domain_from_config, statistics, height_profile
    from grain_dem.io import read_particles, read_contacts, read_snapshot

    args.output.mkdir(parents=True, exist_ok=True)
    rows, pair_rows, packings, profiles, before_packings = [], [], {}, {}, {}
    for seed in SEEDS:
        before_bytes = None
        for mode in ("control", "shaken"):
            path = args.directory / f"seed-{seed}-{mode}"
            config = tomllib.loads(run_file(path, "grain.toml").read_text())
            summary = json.loads((path / "summary.json").read_text())
            resource = json.loads((path / "resource.json").read_text())
            p = read_particles(path / "particles.csv")
            c = read_contacts(path / "contacts.csv")
            domain = domain_from_config(config)
            stats, _ = statistics(p, *domain, c)
            snapshot = path / "snapshots/snapshot-000003000000.bin"
            before, _, _ = read_snapshot(snapshot)
            before_packings[seed] = before
            raw_before = snapshot.read_bytes()
            if before_bytes is not None and raw_before != before_bytes:
                raise ValueError(f"Unpaired states at vibration start: {seed}")
            before_bytes = raw_before
            if len(p.ids) != 30 or not np.all(p.radius == 35e-6):
                raise ValueError("Particle count/radius changed")
            lengths, periodic, floor = domain
            axis = (np.arange(128)+0.5)/128
            xx, yy = np.meshgrid(axis*lengths[0], axis*lengths[1])
            surface = np.full_like(xx, floor)
            for center, radius in zip(p.position, p.radius):
                dx, dy = xx-center[0], yy-center[1]
                dx -= np.rint(dx/lengths[0])*lengths[0]
                dy -= np.rint(dy/lengths[1])*lengths[1]
                inside = radius**2-dx*dx-dy*dy
                surface = np.maximum(surface, np.where(inside >= 0, center[2]+np.sqrt(np.maximum(inside,0)), floor))
            record = dict(seed=seed, condition=mode, status=summary["status"], time_s=summary["time_s"],
                          steps=summary["steps"], bed_height_um=stats["bed_height_m"]*1e6,
                          solid_fraction=stats["solid_fraction"], mean_coordination=stats["mean_coordination"],
                          surface_rms_um=float(np.std(surface))*1e6, bulk_solid_fraction=stats["bulk_solid_fraction"],
                          kinetic_energy_j=summary["kinetic_energy_j"], force_ratio=summary["force_ratio"],
                          translational_kinetic_energy_j=summary.get("translational_kinetic_energy_j"),
                          rotational_kinetic_energy_j=summary.get("rotational_kinetic_energy_j"),
                          max_overlap_ratio=summary["max_overlap_ratio"], **resource)
            rows.append(record)
            packings[seed, mode] = p
            profiles[seed, mode] = height_profile(p, lengths, np.linspace(0, 350e-6, 71), c)
            destination = args.output / f"seed-{seed}-{mode}"
            destination.mkdir(exist_ok=True)
            for name in ("grain.toml", "initial.csv", "particles.csv", "contacts.csv", "summary.json", "resource.json", "grain.log"):
                shutil.copy2(run_file(path, name), destination / name)
            shutil.copy2(snapshot, destination / "before-vibration.bin")
            with (destination / "before.csv").open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(("id","x","y","z","r","vx","vy","vz","wx","wy","wz","qw","qx","qy","qz"))
                for i, pid in enumerate(before.ids):
                    writer.writerow([int(pid),*before.position[i],before.radius[i],*before.velocity[i],
                                     *before.omega[i],*before.orientation[i]])
            write_json(destination / "before-statistics.json", statistics(before, *domain)[0])
            write_json(destination / "statistics.json", stats)
        control, shaken = (packings[seed, mode] for mode in ("control", "shaken"))
        displacement = shaken.position-control.position
        displacement[:,:2] -= np.rint(displacement[:,:2]/lengths[:2])*lengths[:2]
        a, b = rows[-2:]
        pair = {"seed": seed, "before_states_identical": True,
                "particle_displacement_rms_um": float(np.sqrt(np.mean(np.sum(displacement**2,axis=1))))*1e6}
        for key in ("bed_height_um", "solid_fraction", "mean_coordination", "surface_rms_um"):
            pair["delta_"+key] = b[key]-a[key]
        pair_rows.append(pair)
    write_json(args.output / "comparison.json", {"cases": rows, "pairs": pair_rows})
    for name, records in (("cases.csv", rows), ("pairs.csv", pair_rows)):
        with (args.output / name).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(records[0]))
            writer.writeheader()
            writer.writerows(records)
    fig = plt.figure(figsize=(15, 14))
    theta, phi = np.meshgrid(np.linspace(0,2*np.pi,20), np.linspace(0,np.pi,12))
    unit = (np.sin(phi)*np.cos(theta), np.sin(phi)*np.sin(theta), np.cos(phi))
    display = [(seed,mode,before_packings[seed] if mode == "before" else packings[seed,mode])
               for seed in SEEDS for mode in ("before","control","shaken")]
    for index, (seed, mode, p) in enumerate(display, 1):
        ax = fig.add_subplot(3,3,index, projection="3d")
        for pid, center, radius in zip(p.ids,p.position,p.radius):
            for ix in (-1,0,1):
                for iy in (-1,0,1):
                    shifted = center+np.array([ix*lengths[0],iy*lengths[1],0])
                    if np.any(shifted[:2]+radius < 0) or np.any(shifted[:2]-radius > lengths[:2]):
                        continue
                    xyz = [(shifted[k]+radius*unit[k])*1e6 for k in range(3)]
                    mask = (xyz[0]<0)|(xyz[0]>lengths[0]*1e6)|(xyz[1]<0)|(xyz[1]>lengths[1]*1e6)
                    for value in xyz:
                        value[mask] = np.nan
                    ax.plot_surface(*xyz, color=plt.cm.turbo((pid-1)/30), linewidth=0, antialiased=True)
        if mode == "before":
            stats = statistics(p,lengths,periodic,floor)[0]
            detail = f"H={stats['bed_height_m']*1e6:.1f} µm, φ={stats['solid_fraction']:.3f}"
            label = "Before vibration (0.3 s)"
        else:
            row = next(row for row in rows if row["seed"] == seed and row["condition"] == mode)
            detail = f"H={row['bed_height_um']:.1f} µm, φ={row['solid_fraction']:.3f}, Z={row['mean_coordination']:.2f}"
            label = "Settled control" if mode == "control" else "Settled after vibration"
        ax.set(xlim=(0,240),ylim=(0,240),zlim=(0,320),xlabel="x [µm]",ylabel="y [µm]",zlabel="z [µm]",
               title=f"Seed {seed} | {label}\n{detail}")
        ax.set_box_aspect([240,240,320])
        ax.view_init(elev=23,azim=-55)
    fig.suptitle("30 equal spheres | periodic x/y | identical particle colours across each pair",fontsize=13)
    fig.tight_layout()
    fig.savefig(args.output / "comparison.png", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(1,3,figsize=(12,4),sharey=True)
    for ax, seed in zip(axes,SEEDS):
        for mode in ("control","shaken"):
            profile = profiles[seed,mode]
            ax.plot(profile["solid_fraction"],.5e6*(profile["z_low"]+profile["z_high"]),label=mode)
        ax.set(xlabel="Solid volume fraction",title=f"Seed {seed}",ylim=(0,320))
        ax.legend()
        ax.grid(alpha=.25)
    axes[0].set_ylabel("Height [µm]")
    fig.tight_layout()
    fig.savefig(args.output / "profiles.png",dpi=160)
    plt.close(fig)
    write_json(args.output / "provenance.json", {"raw_runs": str(args.directory),
        "execution": json.loads((args.directory / "execution.json").read_text()),
        "surface_grid": [128,128], "pairing": "byte-identical snapshot at t=0.3 s",
        "all_converged": all(row["status"] in ("converged", "geometry_converged") for row in rows)})
    print(json.dumps({"cases": rows,"pairs":pair_rows}, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command",required=True)
    prep = sub.add_parser("prepare")
    prep.add_argument("directory",type=Path)
    prep.add_argument("--runhand-pythonpath",type=Path)
    prep.add_argument("--kinetic-scope",choices=("total","translation"),default="total")
    execute = sub.add_parser("run")
    execute.add_argument("directory",type=Path)
    execute.add_argument("--executable",type=Path,required=True)
    execute.add_argument("--workers",type=int,default=6)
    report = sub.add_parser("analyse")
    report.add_argument("directory",type=Path)
    report.add_argument("output",type=Path)
    args = parser.parse_args()
    args.directory = args.directory.resolve()
    {"prepare":prepare,"run":run,"analyse":analyse}[args.command](args)


if __name__ == "__main__":
    main()
