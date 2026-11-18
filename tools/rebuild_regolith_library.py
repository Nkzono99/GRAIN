#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Reconvert all bundled originals offline into a new library; compute-node task.

The checked-in models remain unchanged. Re-fitting with a new sphere count or
dependency version can change simulation results; use the new output explicitly.
"""
import argparse
import json
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from grain_dem.regolith import catalog, export_models, resources
from grain_dem.shape_conversion import convert_stl


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--spheres", type=int, default=24)
    parser.add_argument("--resolution", type=int, default=100)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("output already exists")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".grain-rebuild-", dir=args.output.parent) as temporary:
        temporary = Path(temporary)
        stage = temporary / "rebuilt"
        stage.mkdir()
        export_models(temporary / "originals")
        entries = []
        for entry in catalog():
            name = entry["directory"]
            meta = convert_stl(temporary / "originals" / name / "original.stl.gz", stage / name,
                               units="um", spheres=args.spheres, resolution=args.resolution)
            entries.append(dict(directory=name, **meta))
            print(name, meta["fitting"], flush=True)
        for name in ("LICENSE.txt", "CITATION.txt", "10084-micro-LWT.dat"):
            (stage / name).write_bytes(resources().joinpath(name).read_bytes())
        (stage / "library.json").write_text(json.dumps(entries, indent=2) + "\n")
        if args.output.exists():
            raise FileExistsError(args.output)
        stage.rename(args.output)


if __name__ == "__main__":
    main()
