#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Download and convert Apollo 11 micro-CT shapes from NIST DOI 10.18434/mds2-3043.

Run on a compute node. Downloads ZIP members via HTTP Range. Existing models
and recorded mesh rejections are retained so a run can be resumed.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path
import sys
import tempfile

import numpy as np
import requests
from remotezip import RemoteZip
from urllib3.util.retry import Retry

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from grain_dem.shape_conversion import BASE, convert_stl, write_nist_notices

TABLE = "10084-micro-LWT.dat"
ARCHIVE_URL = BASE + "10084-14163-files/10084-microCT.zip"
GROUPS = ("compact", "elongated", "flat")


def select_candidates(table):
    candidates = {group: [] for group in GROUPS}
    for line in table.read_text().splitlines():
        columns = line.split()
        try:
            volume, faces, length, width, thickness = map(float, columns[2:7])
        except (ValueError, IndexError):
            continue
        if min(volume, width, thickness) <= 0:
            continue
        diameter = 2 * np.cbrt(3 * volume / (4 * np.pi))
        if not (20 < diameter < 110 and 200 < faces < 300000):
            continue
        lw, wt = length / width, width / thickness
        if length / thickness < 1.6:
            group, score = "compact", length / thickness
        elif lw > 1.45 and wt < 1.55:
            group, score = "elongated", abs(lw - 1.8) + abs(wt - 1.2)
        elif wt > 1.5 and lw < 1.45:
            group, score = "flat", abs(wt - 1.8) + abs(lw - 1.2)
        else:
            continue
        row = dict(group=group, table_diameter_um=diameter, table_L_um=length,
                   table_W_um=width, table_T_um=thickness, L_over_W=lw, W_over_T=wt)
        candidates[group].append((score + abs(diameter - 65) / 100, columns[0], row))
    return candidates


def write_json(path, value):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def prepare_group(group, candidates, output, limit, spheres, resolution, max_bound):
    paths = sorted(output.glob(f"{group}-*/provenance.json"),
                   key=lambda path: int(path.parent.name.rsplit("-", 1)[1]))
    entries = [dict(directory=path.parent.name, **json.loads(path.read_text())) for path in paths]
    used = {entry["member"] for entry in entries}
    next_id = max((int(entry["directory"].rsplit("-", 1)[1]) for entry in entries), default=0) + 1
    rejection_path = output / f".rejected-{group}.json"
    rejected = json.loads(rejection_path.read_text()) if rejection_path.exists() else {}
    rejected = {key: row for key, row in rejected.items() if key not in used}
    if limit is not None and len(entries) >= limit:
        return entries, rejected
    with requests.Session() as session:
        session.mount("https://", requests.adapters.HTTPAdapter(max_retries=Retry(
            total=4, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504))))
        with RemoteZip(ARCHIVE_URL, timeout=90, session=session) as archive:
            members = {Path(name).name: name for name in archive.namelist()}
            for _, name, row in sorted(candidates):
                if limit is not None and len(entries) >= limit:
                    break
                member = members.get(Path(name).name + ".gz") or members.get(Path(name).name)
                key = member or name
                if key in used:
                    continue
                if key in rejected:
                    previous = rejected[key]
                    if (previous["reason"] != "Shape exceeds the requested bound"
                            or max_bound <= previous.get("max_bound", 1.9)):
                        continue
                if member is None:
                    rejected[key] = dict(row, reason="STL missing from archive")
                    write_json(rejection_path, rejected)
                    continue
                raw = archive.read(member)
                if member.endswith(".gz"):
                    raw = gzip.decompress(raw)
                directory = f"{group}-{next_id:02d}"
                with tempfile.TemporaryDirectory(prefix=f".{group}-stl-", dir=output) as temporary:
                    source = Path(temporary) / "original.stl"
                    source.write_bytes(raw)
                    try:
                        meta = convert_stl(source, output / directory, units="um",
                                           spheres=spheres, resolution=resolution,
                                           metadata=dict(dataset_doi="10.18434/mds2-3043", member=member, **row),
                                           max_bound=max_bound)
                    except ValueError as exc:
                        reason = str(exc)
                        if not reason.startswith(("STL must be", "STL has invalid volume inertia",
                                                  "Shape exceeds", "Shape resolution is too low")):
                            raise
                        rejected[key] = dict(row, reason=reason)
                        if reason == "Shape exceeds the requested bound":
                            rejected[key]["max_bound"] = max_bound
                        write_json(rejection_path, rejected)
                        print(f"SKIP {key} {reason}", flush=True)
                        continue
                entries.append(dict(directory=directory, **meta))
                used.add(member)
                if key in rejected:
                    del rejected[key]
                    write_json(rejection_path, rejected)
                next_id += 1
                print(directory, member, "coverage", meta["fitting"]["interior_voxel_coverage"], flush=True)
    if limit is not None and len(entries) < limit:
        raise ValueError(f"Only {len(entries)} valid {group} shapes")
    return entries, rejected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--per-group", type=int, default=8)
    mode.add_argument("--all-candidates", action="store_true")
    parser.add_argument("--spheres", type=int, default=24)
    parser.add_argument("--resolution", type=int, default=100)
    parser.add_argument("--workers", type=int, choices=(1, 2, 3), default=1,
                        help="number of shape groups processed in parallel")
    parser.add_argument("--max-bound", type=float, default=1.9,
                        help="maximum normalized mesh radius (default 1.9, use inf to disable)")
    args = parser.parse_args()
    if not 1 <= args.spheres <= 512 or not 20 <= args.resolution <= 512 or not args.max_bound > 0:
        parser.error("require 1..512 spheres, resolution 20..512 and a positive bound")
    if not args.all_candidates and args.per_group < 1:
        parser.error("--per-group must be positive")
    args.output.mkdir(parents=True, exist_ok=True)
    table = args.output / TABLE
    if not table.exists():
        response = requests.get(BASE + "10084-14163-files/" + TABLE, timeout=90)
        response.raise_for_status()
        table.write_bytes(response.content)
    write_nist_notices(args.output)
    candidates = select_candidates(table)
    limit = None if args.all_candidates else args.per_group
    tasks = [(group, rows, args.output, limit, args.spheres, args.resolution, args.max_bound)
             for group, rows in candidates.items()]
    print("Table candidates:", {group: len(rows) for group, rows in candidates.items()}, flush=True)
    if args.workers == 1:
        results = [prepare_group(*task) for task in tasks]
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures = [pool.submit(prepare_group, *task) for task in tasks]
            results = [future.result() for future in futures]
    library = [entry for entries, _ in results for entry in entries]
    rejected = [dict(member=key, **row) for _, skips in results for key, row in skips.items()]
    write_json(args.output / "library.json", library)
    write_json(args.output / "rejected.json", rejected)
    print(f"Complete: {len(library)} distinct measured shapes, {len(rejected)} excluded", flush=True)


if __name__ == "__main__":
    main()
