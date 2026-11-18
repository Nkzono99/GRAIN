#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Vendor an existing NIST conversion library without changing its geometry.

Run on a compute node. Originals are gzip-compressed losslessly; existing
OBJ/clump/occupancy files retain their bytes. All source hashes are verified.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
from grain_dem.shape_conversion import nist_metadata, write_provenance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--modified-date", required=True, help="date the original conversions were made")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("output already exists")
    entries = json.loads((args.source / "library.json").read_text())
    names = [entry["directory"] for entry in entries]
    if len(set(names)) != len(names) or any(Path(n).name != n or n in {".", ".."} for n in names):
        parser.error("invalid or duplicate model directory")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".grain-vendor-", dir=args.output.parent) as temporary:
        stage = Path(temporary) / "library"
        stage.mkdir()
        shutil.copy2(ROOT / "LICENSES/LicenseRef-NIST-Data.txt", stage / "LICENSE.txt")
        (stage / "CITATION.txt").write_text(
            "Source: National Institute of Standards and Technology (NIST).\n"
            "Citation supplied by the dataset's 3043_README.txt:\n"
            "Edward Garboczi (2023), 3D shape and size data for 10084 and 14163 lunar\n"
            "regolith particles, Version 1.0.0, National Institute of Standards and\n"
            "Technology, https://doi.org/10.18434/mds2-3043 (Accessed: 2026-11-18).\n\n"
            "Dataset README: https://data.nist.gov/od/ds/mds2-3043/3043_README.txt\n"
            "Terms: https://www.nist.gov/open/license (see LICENSE.txt).\n"
            "Source sample: Apollo 11 lunar regolith 10084 (micro-CT).\n"
            "GRAIN converted the data; see each provenance.json for date and changes.\n")
        (stage / "README.txt").write_text(
            "24 measured Apollo 11 regolith models, 8 each compact/elongated/flat.\n"
            "Groups are selected by aspect ratio, not mineralogy or population frequency.\n"
            "original.stl.gz: unchanged NIST STL bytes after decompression; units micrometres.\n"
            "particle_unit.obj: full surface, COM origin, right-handed principal axes,\n"
            "  equivalent-volume radius 1. Multiply vertices by radius in metres for SI.\n"
            "particle_display.obj: simplified surface in the same normalized frame.\n"
            "particle.clump: 24 overlapping contact spheres, mesh-derived mass/inertia.\n"
            "occupancy.npz: filled voxel grid (approximate geometry).\n"
            "provenance.json: source member, SHA-256, transform, fit and dated modifications.\n"
            "Retain LICENSE.txt, CITATION.txt and provenance.json when redistributing.\n"
            "Contact proxies cover only about 33-69% of the interior voxels.\n"
            "Visible surfaces may overlap each other/the floor during DEM simulation.\n"
            "This is a reusable geometric subset, not a validated lunar soil model.\n")
        shutil.copy2(args.source / "10084-micro-LWT.dat", stage / "10084-micro-LWT.dat")
        catalog = []
        for entry in entries:
            name = entry["directory"]
            source = args.source / name
            meta = json.loads((source / "provenance.json").read_text())
            if meta.get("dataset_doi") != "10.18434/mds2-3043":
                raise ValueError(f"Not the NIST dataset: {name}")
            raw = ((source / "original.stl").read_bytes() if (source / "original.stl").exists()
                   else gzip.decompress((source / "original.stl.gz").read_bytes()))
            if hashlib.sha256(raw).hexdigest() != meta["original_sha256"]:
                raise ValueError(f"Original STL hash mismatch: {name}")
            target = stage / name
            target.mkdir()
            (target / "original.stl.gz").write_bytes(gzip.compress(raw, mtime=0))
            for filename in ("particle_unit.obj", "particle_display.obj", "particle.clump", "occupancy.npz"):
                shutil.copy2(source / filename, target / filename)
            meta = nist_metadata(meta, args.modified_date)
            meta["original_storage"] = "gzip; original_sha256 hashes the decompressed STL bytes"
            meta = write_provenance(target, meta)
            catalog.append(dict(directory=name, **meta))
            print(name, flush=True)
        (stage / "library.json").write_text(json.dumps(catalog, indent=2) + "\n")
        if args.output.exists():
            raise FileExistsError(args.output)
        stage.rename(args.output)
    print(f"Vendored {len(catalog)} models to {args.output}")


if __name__ == "__main__":
    main()
