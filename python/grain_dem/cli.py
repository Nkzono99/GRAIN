# SPDX-License-Identifier: MPL-2.0
"""Python command line: analyse, plot and export DEM packings."""

import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tomllib

from .analysis import domain_from_config, statistics
from .export import export_beach, dumps_toml, provenance
from .io import read_particles, read_contacts


def _runner(executable=None):
    """Explicit choice, environment, sibling installation, then PATH."""
    requested = executable or os.environ.get("GRAIN_EXECUTABLE") or os.environ.get("PEM3D_EXECUTABLE")
    if requested:
        found = shutil.which(requested)
    else:
        sibling = Path(sys.executable).parent / "grain-sim"
        found = str(sibling) if sibling.is_file() and os.access(sibling, os.X_OK) else shutil.which("grain-sim")
    if not found:
        raise ValueError("Fortran runner not found; reinstall grain-dem with pip, use make install PREFIX=/path/to/venv, or set GRAIN_EXECUTABLE")
    return found


def _toml(path):
    with Path(path).open("rb") as stream:
        return tomllib.load(stream)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    # Preserve the convenient direct CONFIG.toml spelling through the Python CLI.
    if argv and not argv[0].startswith("-") and argv[0] not in {"init", "run", "analyse", "export-beach", "models"}:
        argv.insert(0, "run")
    parser = argparse.ArgumentParser(prog="grain")
    commands = parser.add_subparsers(dest="command", required=True)
    from .regolith import add_parser, dispatch
    add_parser(commands)
    init = commands.add_parser("init", help="write a complete 30-sphere parameter file")
    init.add_argument("config", type=Path)
    run = commands.add_parser("run", help="run the Fortran DEM executable")
    run.add_argument("config", type=Path)
    run.add_argument("--executable", help="Fortran executable (normally found beside this CLI)")
    analyse = commands.add_parser("analyse", help="packing fraction and coordination by height")
    analyse.add_argument("particles", type=Path)
    analyse.add_argument("--config", type=Path, required=True)
    analyse.add_argument("--contacts", type=Path)
    analyse.add_argument("--bins", type=int, default=20)
    analyse.add_argument("--output", type=Path, required=True, help="directory for statistics.json and profile.csv")
    analyse.add_argument("--plot", action="store_true")
    export = commands.add_parser("export-beach", help="write BEACH geometry or a complete case from a template")
    export.add_argument("particles", type=Path)
    export.add_argument("--config", type=Path, required=True)
    export.add_argument("--contacts", type=Path)
    export.add_argument("--template", type=Path)
    export.add_argument("--output", type=Path, required=True)
    export.add_argument("--overlap", choices=("shrink", "keep"), default="shrink")
    export.add_argument("--fine-subdivisions", type=int, default=3)
    export.add_argument("--coarse-subdivisions", type=int, default=2)
    export.add_argument("--floor-cells", type=int, default=20)
    export.add_argument("--headroom", type=float)
    args = parser.parse_args(argv)
    try:
        if args.command == "models":
            return dispatch(args)
        if args.command == "init":
            template = Path(__file__).parent / "templates" / "packing30.toml"
            args.config.parent.mkdir(parents=True, exist_ok=True)
            with args.config.open("x", encoding="utf-8") as stream:
                stream.write(template.read_text(encoding="utf-8"))
            print(f"Wrote {args.config}; edit the TOML, then run: grain {args.config}")
            return 0
        if args.command == "run":
            executable = _runner(args.executable)
            return subprocess.call([executable, str(args.config)])
        packing = read_particles(args.particles)
        config = _toml(args.config)
        if config.get("particles", {}).get("shape_file") or config.get("particles", {}).get("shape_files"):
            raise ValueError("Rigid clump results require shape-aware processing; "
                             "use tools/export_clump_scene.py for OBJ and animation. "
                             "Sphere packing statistics and export-beach are not supported.")
        if args.command == "analyse":
            if args.bins < 1:
                raise ValueError("bins must be positive")
            lengths, periodic, floor = domain_from_config(config)
            contacts = read_contacts(args.contacts) if args.contacts else None
            summary, profile = statistics(packing, lengths, periodic, floor, contacts, args.bins)
            args.output.mkdir(parents=True, exist_ok=True)
            (args.output/"statistics.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
            with (args.output/"profile.csv").open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(profile)
                writer.writerows(zip(*profile.values()))
            if args.plot:
                from .plot import plot_packing
                plot_packing(packing, args.output/"packing.png", profile)
            print(json.dumps(summary, indent=2, allow_nan=False))
        else:
            template = _toml(args.template) if args.template else None
            case, receipt = export_beach(packing, config, template, overlap=args.overlap,
                                        fine_subdivisions=args.fine_subdivisions, coarse_subdivisions=args.coarse_subdivisions,
                                        floor_cells=args.floor_cells, headroom=args.headroom)
            receipt["sources"] = provenance({"particles": args.particles, "config": args.config,
                                             "contacts": args.contacts, "template": args.template})
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text("# Generated by GRAIN; see adjacent .export.json for geometry provenance.\n"+dumps_toml(case))
            args.output.with_suffix(".export.json").write_text(json.dumps(receipt, indent=2, allow_nan=False)+"\n")
            print(f"Wrote {receipt['kind']}: {args.output}; {len(packing.ids)} spheres, {receipt['estimated_panels']} panels")
        return 0
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(1, f"GRAIN: {exc}\n")


if __name__ == "__main__":
    sys.exit(main())
