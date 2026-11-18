# SPDX-License-Identifier: MPL-2.0
"""STL conversion and deterministic voxel clump fitting; optional shape dependencies."""
from datetime import datetime, timezone
import gzip
import hashlib
from importlib.metadata import version
import io
import json
from pathlib import Path
import tempfile

from .regolith import resources

BASE = "https://data.nist.gov/od/ds/ark:/88434/mds2-3043/"


def nist_metadata(meta, modified_date=None):
    """Attach the data terms and describe GRAIN's modifications, not NIST's."""
    return dict(meta, dataset_doi="10.18434/mds2-3043", sample="Apollo 11 10084",
                archive_url=BASE + "10084-14163-files/10084-microCT.zip",
                attribution="National Institute of Standards and Technology (NIST)",
                license="LicenseRef-NIST-Data", license_url="https://www.nist.gov/open/license",
                modified_by="GRAIN contributors",
                modification_date=modified_date or datetime.now(timezone.utc).date().isoformat(),
                modifications=["STL to OBJ; reverse triangle winding when recorded",
                               "Translate to mass centre and rotate to right-handed principal axes",
                               "Normalize to equivalent-volume radius 1",
                               "Simplify display mesh; voxelize occupancy; fit overlapping contact spheres"],
                use_notes="Measured surface geometry; coarse contact proxy. Neither the proxy nor "
                          "the occupancy grid is an exact representation of the CT surface.")


def write_nist_notices(output):
    for name in ("LICENSE.txt", "CITATION.txt"):
        (Path(output) / name).write_bytes(resources().joinpath(name).read_bytes())


def write_provenance(output, meta):
    output = Path(output)
    meta = dict(meta, files_sha256={path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                                  for path in sorted(output.iterdir())
                                  if path.is_file() and path.name != "provenance.json"})
    (output / "provenance.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")
    return meta


def convert_stl(source_path, output, *, units, spheres=24, resolution=100,
                display_faces=400, source=None, license_file=None, metadata=None,
                max_bound=None):
    """Convert a closed connected STL to a reusable model directory, offline.

    Source units are mandatory. Adjacent provenance/notices are inherited only
    when the decompressed source hash and units match. Arbitrary inputs are
    never automatically attributed or licensed to NIST.
    """
    if units not in {"m", "mm", "um"}:
        raise ValueError("units must be m, mm or um")
    if not 1 <= spheres <= 512 or not 20 <= resolution <= 512 or display_faces < 4:
        raise ValueError("require 1..512 spheres, resolution 20..512 and >=4 display faces")
    output, source_path = Path(output), Path(source_path)
    if output.exists():
        raise FileExistsError(f"Output already exists: {output}")
    _dependencies()
    raw = source_path.read_bytes()
    if source_path.suffix == ".gz":
        raw = gzip.decompress(raw)
    digest = hashlib.sha256(raw).hexdigest()
    unit_name = {"m": "metre", "mm": "millimetre", "um": "micrometre"}[units]
    previous = source_path.parent / "provenance.json"
    inherited = {}
    if metadata is not None:
        inherited = dict(metadata)
    elif previous.is_file():
        candidate = json.loads(previous.read_text())
        if candidate.get("original_sha256") == digest:
            inherited = candidate
    if inherited and inherited.get("original_units", unit_name) != unit_name:
        raise ValueError("Source units disagree with the retained provenance")
    if inherited.get("original_sha256", digest) != digest:
        raise ValueError("Source SHA-256 disagrees with provenance")
    mesh = trimesh.load(io.BytesIO(raw), file_type="stl", force="mesh", process=True)
    if not (len(mesh.faces) and np.isfinite(mesh.vertices).all() and mesh.is_watertight
            and mesh.is_winding_consistent and mesh.body_count == 1 and mesh.volume != 0):
        raise ValueError("STL must be a closed, connected, consistently wound finite volume mesh")
    reverse = mesh.volume < 0
    if reverse:
        mesh.invert()
    mesh.apply_scale({"m": 1, "mm": 1e-3, "um": 1e-6}[units])
    center = mesh.center_mass.copy()
    inertia, axes = np.linalg.eigh(mesh.moment_inertia)
    if not np.isfinite(inertia).all() or np.any(inertia <= 0):
        raise ValueError("STL has invalid volume inertia")
    if np.linalg.det(axes) < 0:
        axes[:, 0] *= -1
    radius = float((mesh.volume * 3 / (4 * np.pi)) ** (1 / 3))
    mesh.vertices = (mesh.vertices - center) @ axes / radius
    mesh_bound = float(np.linalg.norm(mesh.vertices, axis=1).max())
    if max_bound is not None and mesh_bound >= max_bound:
        raise ValueError("Shape exceeds the requested bound")
    centers, radii, fitting = fit_clump(mesh, spheres, resolution)
    bound = float(max(mesh_bound, np.max(np.linalg.norm(centers, axis=1) + radii)))
    inertia = inertia / radius**5
    meta = {key: value for key, value in inherited.items() if key not in {"files_sha256", "directory"}}
    history = list(meta.pop("conversion_history", []))
    if inherited:
        history.append({key: inherited[key] for key in ("modification_date", "converter", "fitting")
                        if key in inherited})
    meta.update(original_sha256=digest, original_units=unit_name, original_filename=source_path.name,
                reversed_triangle_winding=bool(reverse), source_equivalent_radius_m=radius,
                principal_axes_columns=axes.tolist(), origin_shift_m=center.tolist(),
                normalized_volume=float(mesh.volume), normalized_principal_inertia=inertia.tolist(),
                bound=bound, mesh_faces=len(mesh.faces), fitting=fitting,
                modification_date=datetime.now(timezone.utc).date().isoformat(),
                modifications=["STL conversion, COM/principal-axis alignment, equivalent-radius normalization",
                               "Display simplification, voxel occupancy and contact sphere fit"],
                converter={"name": "grain_dem.shape_conversion.convert_stl", "format_version": 1,
                           "numpy": version("numpy"), "trimesh": version("trimesh"),
                           "scipy": version("scipy"), "display_faces_requested": display_faces,
                           "occupancy_resolution": 100, "fit_seed": 42},
                conversion_history=history)
    if source:
        meta["source"] = source
    meta.setdefault("license", "unspecified; consult the input data rights holder")
    if license_file:
        meta["license"] = "See LICENSE.txt supplied with the input"
    elif meta.get("dataset_doi") == "10.18434/mds2-3043":
        meta = nist_metadata(meta)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".grain-convert-", dir=output.parent) as temporary:
        stage = Path(temporary) / "model"
        stage.mkdir()
        (stage / "original.stl.gz").write_bytes(gzip.compress(raw, mtime=0))
        mesh.export(stage / "particle_unit.obj")
        si_mesh = mesh.copy()
        si_mesh.apply_scale(radius)
        si_mesh.export(stage / "particle_si.obj", digits=17)
        if len(mesh.faces) > display_faces:
            try:
                display = mesh.simplify_quadric_decimation(face_count=display_faces)
            except ImportError as exc:
                raise ValueError("Display simplification requires grain-dem[shapes]") from exc
        else:
            display = mesh.copy()
        display.export(stage / "particle_display.obj")
        with (stage / "particle.clump").open("w") as stream:
            stream.write(f"GRAINCLUMP1\n{len(radii)}\n")
            stream.write(" ".join(format(x, ".17g") for x in [mesh.volume, *inertia, bound]) + "\n")
            np.savetxt(stream, np.column_stack([centers, radii]), fmt="%.17g")
        grid = mesh.voxelized(mesh.extents.max() / 100).fill()
        np.savez_compressed(stage / "occupancy.npz", matrix=grid.matrix, transform=grid.transform)
        if license_file:
            (stage / "LICENSE.txt").write_bytes(Path(license_file).read_bytes())
        elif meta.get("dataset_doi") == "10.18434/mds2-3043":
            write_nist_notices(stage)
        elif inherited and (source_path.parent / "LICENSE.txt").is_file():
            (stage / "LICENSE.txt").write_bytes((source_path.parent / "LICENSE.txt").read_bytes())
        meta = write_provenance(stage, meta)
        if output.exists():
            raise FileExistsError(f"Output already exists: {output}")
        stage.rename(output)
    return meta


def _dependencies():
    global np, trimesh, distance_transform_edt
    try:
        import numpy as np
        import trimesh
        from scipy.ndimage import distance_transform_edt
    except ImportError as exc:
        raise ValueError("STL conversion requires: pip install 'grain-dem[shapes]'") from exc


def fit_clump(mesh, count=32, resolution=70):
    """Inward-offset voxel sphere fit; mass/inertia come from the measured mesh."""
    _dependencies()
    pitch = float(mesh.extents.max() / resolution)
    grid = mesh.voxelized(pitch).fill()
    padded = np.pad(grid.matrix, 2)
    interior = np.argwhere(padded)
    distance = distance_transform_edt(padded)[tuple(interior.T)] * pitch
    points = trimesh.transform_points(interior - 2, grid.transform)
    radii = np.maximum(0, distance - np.sqrt(3) * pitch)
    # Centres may lie inside previously selected spheres. Restricting centres
    # to uncovered voxels would leave only tiny boundary spheres after step 1.
    rng = np.random.default_rng(42)
    eligible = np.flatnonzero(radii > 2*pitch)
    candidates = np.unique(np.r_[np.argmax(radii), rng.choice(
        eligible, min(1800, len(eligible)), replace=False)])
    samples = rng.choice(len(points), min(8000, len(points)), replace=False)
    covered = np.empty((len(candidates), len(samples)), dtype=np.float32)
    for j, index in enumerate(candidates):
        covered[j] = np.linalg.norm(points[samples]-points[index], axis=1) <= radii[index]
    remaining_sample = np.ones(len(samples), dtype=np.float32)
    remaining = np.ones(len(points), dtype=bool)
    centers, sizes = [], []
    for _ in range(count):
        gains = covered @ remaining_sample
        best = int(np.argmax(gains))
        if gains[best] <= 0:
            break
        index = candidates[best]
        radius = radii[index]
        center = points[index]
        centers.append(center)
        sizes.append(radius)
        remaining &= np.linalg.norm(points - center, axis=1) > radius
        remaining_sample *= 1-covered[best]
    if not sizes:
        raise ValueError("Shape resolution is too low to fit an interior sphere")
    return np.array(centers), np.array(sizes), {
        "voxel_pitch_equivalent_radii": pitch,
        "voxel_resolution": resolution,
        "interior_voxel_coverage": float(1 - remaining.mean()),
        "spheres": len(sizes),
        "mass_model": "original CT mesh volume and principal inertia, not sum of overlapping spheres",
    }
