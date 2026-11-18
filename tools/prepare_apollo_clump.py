#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Fetch an Apollo 11 CT particle, convert micrometres to OBJ, fit a rigid clump.

Requires trimesh, scipy, remotezip, requests, fast-simplification. Run on a compute node.
Downloads individual ZIP members via HTTP Range rather than the 1.2 GB archive.
"""
import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import requests
from remotezip import RemoteZip
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from grain_dem.shape_conversion import fit_clump, nist_metadata, write_nist_notices
import trimesh

BASE = "https://data.nist.gov/od/ds/ark:/88434/mds2-3043/"



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--spheres", type=int, default=32)
    parser.add_argument("--resolution", type=int, default=70)
    args = parser.parse_args()
    if not 1 <= args.spheres <= 512 or not 20 <= args.resolution <= 512:
        parser.error('require 1..512 spheres and resolution 20..512')
    args.output.mkdir(parents=True, exist_ok=False)
    response = requests.get(BASE + "10084-14163-files/10084-micro-LWT.dat", timeout=90)
    response.raise_for_status()
    (args.output / "10084-micro-LWT.dat").write_bytes(response.content)
    candidates = []
    for line in response.text.splitlines():
        fields = line.split()
        try:
            volume, faces, length, width, thickness = map(float, fields[2:7])
        except (ValueError, IndexError):
            continue
        diameter = 2 * (3 * volume / (4 * np.pi)) ** (1 / 3)
        if 40 < diameter < 90 and 1.3 < length / thickness < 2.2 and 200 < faces < 250000:
            score = abs(diameter - 70) / 70 + abs(length / thickness - 1.7)
            candidates.append((score, fields[0], diameter))
    if not candidates:
        raise ValueError("No moderately elongated 40–90 micrometre candidate in NIST table")
    archive_url = BASE + "10084-14163-files/10084-microCT.zip"
    with RemoteZip(archive_url, timeout=90) as archive:
        members = {Path(name).name: name for name in archive.namelist()}
        print('ZIP members:', list(members)[:6], flush=True)
        for _, filename, diameter in sorted(candidates)[:30]:
            member = members.get(Path(filename).name + '.gz') or members.get(Path(filename).name)
            if member is None:
                print('Missing candidate:', filename, flush=True)
                continue
            raw = archive.read(member)
            if member.endswith('.gz'):
                raw = gzip.decompress(raw)
            mesh = trimesh.load(io.BytesIO(raw), file_type="stl", force="mesh", process=True)
            print('Candidate:', member, 'closed=', mesh.is_watertight,
                  'volume=', mesh.volume, 'components=', mesh.body_count, flush=True)
            reversed_winding = False
            if mesh.is_watertight and mesh.is_winding_consistent and mesh.body_count == 1 and mesh.volume != 0:
                if mesh.volume < 0:
                    mesh.invert()
                    reversed_winding = True
                break
        else:
            raise ValueError("Candidates were not closed, connected, positively oriented meshes")
    (args.output / "original.stl").write_bytes(raw)
    mesh.apply_scale(1e-6)  # NIST guide: all length-valued data are in micrometres.
    center = mesh.center_mass.copy()
    moments, axes = np.linalg.eigh(mesh.moment_inertia)
    if np.linalg.det(axes) < 0:
        axes[:, 0] *= -1
    mesh.vertices = (mesh.vertices - center) @ axes
    mesh.export(args.output / "particle_si.obj")
    equivalent_radius = (mesh.volume * 3 / (4 * np.pi)) ** (1 / 3)
    mesh.apply_scale(1 / equivalent_radius)
    # This mesh has equivalent-volume radius 1. GRAIN radius sets its SI scale.
    mesh.export(args.output / "particle_unit.obj")
    display = mesh.simplify_quadric_decimation(face_count=min(1200, len(mesh.faces)))
    display.export(args.output / "particle_display.obj")
    centers, radii, fitting = fit_clump(mesh, args.spheres, args.resolution)
    inertia = moments / equivalent_radius**5
    bound = float(max(np.max(np.linalg.norm(centers, axis=1) + radii),
                      np.max(np.linalg.norm(mesh.vertices, axis=1))))
    with (args.output / "particle.clump").open("w") as stream:
        stream.write(f"GRAINCLUMP1\n{len(radii)}\n")
        stream.write(" ".join(format(x, ".17g") for x in [mesh.volume, *inertia, bound]) + "\n")
        np.savetxt(stream, np.column_stack((centers, radii)), fmt="%.17g")
    bead_mesh = trimesh.util.concatenate([
        trimesh.creation.icosphere(subdivisions=2, radius=r).apply_translation(c)
        for c, r in zip(centers, radii)
    ])
    bead_mesh.export(args.output / "contact_proxy_unit.obj")
    manifest = {
        "dataset_doi": "10.18434/mds2-3043", "archive_url": archive_url, "member": member,
        "original_sha256": hashlib.sha256(raw).hexdigest(), "sample": "Apollo 11 10084",
        "reversed_triangle_winding": reversed_winding,
        "selection": "closed connected grain, 40–90 um diameter, moderate elongation near 1.7",
        "original_units": "micrometre", "obj_si_units": "metre",
        "source_equivalent_radius_m": float(equivalent_radius), "table_diameter_um": diameter,
        "origin_shift_m": center.tolist(), "principal_axes_columns": axes.tolist(),
        "normalized_volume": float(mesh.volume), "normalized_principal_inertia": inertia.tolist(),
        "proxy_bound_equivalent_radii": bound, "mesh_faces": len(mesh.faces),
        "fitting": fitting,
        "use_notes": "Original exterior used for OBJ; inward-offset voxel sphere union used for contact. "
                     "Fine asperities omitted; no adhesion calibration is implied.",
    }
    manifest = nist_metadata(manifest)
    write_nist_notices(args.output)
    (args.output / "provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2), flush=True)


if __name__ == "__main__":
    main()
