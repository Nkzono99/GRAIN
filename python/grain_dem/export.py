# SPDX-License-Identifier: MPL-2.0
"""Convert a periodic DEM geometry to native BEACH TOML."""

from copy import deepcopy
import hashlib
import json
from pathlib import Path

import numpy as np

from .analysis import domain_from_config, overlap_metrics, vertical_exposure


def _value(value):
    if isinstance(value, bool):
        return str(value).lower()
    if isinstance(value, str):
        return json.dumps(value, ensure_ascii=False)
    if isinstance(value, (int, float)):
        if not np.isfinite(value):
            raise ValueError("TOML values must be finite")
        return repr(value)
    if isinstance(value, list):
        return "[" + ", ".join(_value(item) for item in value) + "]"
    raise ValueError(f"Unsupported TOML value {type(value).__name__}")


def dumps_toml(data):
    """Serialize the scalar, table and array-of-table subset used by BEACH."""
    lines = []

    def table(values, path=(), array=False):
        if path:
            key = ".".join(json.dumps(part) for part in path)
            lines.extend(["", ("[[" if array else "[") + key + ("]]" if array else "]")])
        for key, value in values.items():
            if isinstance(value, dict) or (isinstance(value, list) and value and isinstance(value[0], dict)):
                continue
            lines.append(f"{json.dumps(key)} = {_value(value)}")
        for key, value in values.items():
            if isinstance(value, dict):
                table(value, (*path, key))
            elif isinstance(value, list) and value and isinstance(value[0], dict):
                for entry in value:
                    table(entry, (*path, key), array=True)

    table(data)
    return "\n".join(lines) + "\n"


def beach_geometry(packing, config, *, overlap="shrink", max_overlap=1e-3,
                   fine_subdivisions=3, coarse_subdivisions=2, floor_cells=20, headroom=None):
    if config.get("particles", {}).get("shape_file") or config.get("particles", {}).get("shape_files"):
        raise ValueError("Rigid clumps require shape-aware OBJ export, not sphere geometry")
    lengths, periodic, floor = domain_from_config(config)
    if not all(periodic[:2]) or periodic[2]:
        raise ValueError("BEACH periodic2 export requires x/y periodicity")
    if np.any(lengths[:2] <= 2*max(packing.radius)):
        raise ValueError("A sphere intersects its own periodic image")
    if overlap not in ("keep", "shrink"):
        raise ValueError("overlap must be keep or shrink")
    if not np.isfinite(max_overlap) or not 0 <= max_overlap <= 1e-3:
        raise ValueError("max_overlap must lie in [0, 1e-3]")
    if not 0 <= coarse_subdivisions <= fine_subdivisions <= 5 or floor_cells < 1:
        raise ValueError("Invalid mesh resolution")
    measured, scale = overlap_metrics(packing, lengths, periodic, floor)
    if measured > max_overlap + 1e-12:
        raise ValueError(f"DEM overlap ratio {measured:.6g} exceeds {max_overlap:g}; settle or stiffen the packing")
    # A fixed roundoff margin guarantees disjoint spheres/floor after formatting.
    scale = min(1.0, scale*(1-1e-10)) if overlap == "shrink" else 1.0
    if headroom is None:
        headroom = 4*float(max(packing.radius))
    if not np.isfinite(headroom) or headroom <= 0:
        raise ValueError("headroom must be positive")
    exposure = vertical_exposure(packing, lengths, periodic)
    top = float(np.max(packing.position[:, 2]+packing.radius*scale))
    box_min = [0.0, 0.0, floor-0.05*float(min(packing.radius))]
    box_max = [float(lengths[0]), float(lengths[1]), top+headroom]
    parts = [{"kind": "plane", "enabled": True, "surface_model": "insulator", "surface_side": "normal_plus",
              "size_x": float(lengths[0]), "size_y": float(lengths[1]), "nx": floor_cells, "ny": floor_cells,
              "center": [float(lengths[0]/2), float(lengths[1]/2), floor]}]
    mapping = []
    for i, (pid, center, radius) in enumerate(zip(packing.ids, packing.position, packing.radius)):
        center = center.copy()
        center[:2] %= lengths[:2]
        subdivision = fine_subdivisions if exposure[i] > 0 else coarse_subdivisions
        parts.append({"kind": "sphere", "enabled": True, "surface_model": "insulator", "surface_side": "outward_closed",
                      "radius": float(radius*scale), "center": center.tolist(), "tessellation": "icosphere",
                      "subdivisions": subdivision})
        # BEACH assigns object IDs in enabled part order, starting at one.
        mapping.append({"particle_id": int(pid), "beach_object_id": i+2,
                        "original_radius_m": float(radius), "exported_radius_m": float(radius*scale),
                        "vertical_exposure_fraction": float(exposure[i]), "subdivisions": subdivision})
        # Contact charge is handed over in the receipt only: BEACH has no input for it yet.
        if packing.charge is not None:
            mapping[-1]["contact_charge_c"] = float(packing.charge[i])
    result = {"domain": {"box_min": box_min, "box_max": box_max, "periodic_axes": ["x", "y"]},
              "fields": {"boundary": "periodic2"}, "mesh": {"parts": parts}}
    receipt = {"schema": 1, "overlap_policy": overlap, "max_dem_overlap_ratio": measured,
               "radius_scale": scale, "floor_object_id": 1, "particles": mapping,
               "estimated_panels": 2*floor_cells**2+sum(20*4**p["subdivisions"] for p in parts[1:]),
               "contact_graph": "Keep the original contacts.csv; exported geometric gaps do not delete DEM bonds."}
    return result, receipt


def export_beach(packing, config, template=None, **options):
    geometry, receipt = beach_geometry(packing, config, **options)
    if template is None:
        receipt["kind"] = "geometry_fragment"
        return geometry, receipt
    result = deepcopy(template)
    if "restart" in result.get("run", {}):
        raise ValueError("Remove run.restart from the template before replacing its geometry")
    if result.get("mesh", {}).get("groups"):
        raise ValueError("Expand template mesh.groups before replacing the geometry")
    if "box_origin" in result.get("domain", {}) or "box_size" in result.get("domain", {}):
        raise ValueError("Template must use explicit box_min/box_max")
    result["domain"] = geometry["domain"]
    result["mesh"] = geometry["mesh"]
    result.setdefault("fields", {})["boundary"] = "periodic2"
    result["fields"].setdefault("periodic", {})["cache_dir"] = ".beach_cache/periodic2"
    # The illumination plane spans the new box; plasma conditions are retained.
    lower, upper = result["domain"]["box_min"], result["domain"]["box_max"]
    for species in result.get("particles", {}).get("species", []):
        source = species.get("source", {})
        if source.get("mode") == "photo_raycast":
            if source.get("inject_face", "z_high") != "z_high":
                raise ValueError("Template photo_raycast source must inject at z_high")
            source["pos_low"] = [lower[0], lower[1], upper[2]]
            source["pos_high"] = upper.copy()
            for key in ("region_mode", "region_low", "region_high"):
                if key in source:
                    raise ValueError("Template source must use explicit pos_low/pos_high")
    receipt["kind"] = "complete_case"
    return result, receipt


def provenance(paths):
    return {name: {"path": str(Path(path).resolve()), "sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest()}
            for name, path in paths.items() if path is not None}
