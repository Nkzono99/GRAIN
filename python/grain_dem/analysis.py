# SPDX-License-Identifier: MPL-2.0
"""Packing statistics, with explicit finite-bed and bulk definitions."""

import numpy as np


def domain_from_config(config):
    domain = config.get("domain", {})
    lengths = np.asarray(domain.get("lengths", [0, 0, 0]), dtype=float)
    axes = domain.get("periodic_axes", [])
    periodic = np.array([axis in axes for axis in ("x", "y", "z")])
    normal = np.asarray(domain.get("floor_normal", [0, 0, 1]), dtype=float)
    if lengths.shape != (3,) or not np.isfinite(lengths).all() or np.any(lengths < 0):
        raise ValueError("Invalid domain lengths")
    if any(axis not in ("x", "y") for axis in axes) or len(set(axes)) != len(axes):
        raise ValueError("Only distinct x/y periodic axes are supported")
    if np.any(lengths[periodic] <= 0):
        raise ValueError("Periodic axes need positive lengths")
    if normal.shape != (3,) or not np.allclose(normal, [0, 0, 1], rtol=0, atol=1e-12):
        raise ValueError("Height statistics and BEACH export require a horizontal +z floor")
    floor = float(domain.get("floor_offset", 0))
    if not np.isfinite(floor):
        raise ValueError("Non-finite floor offset")
    return lengths, periodic, floor


def pair_geometry(packing, lengths, periodic):
    """Yield one row per particle and the minimum-image displacement to later IDs."""
    for i in range(len(packing.ids)-1):
        delta = packing.position[i+1:] - packing.position[i]
        shifts = np.zeros(delta.shape, dtype=int)
        shifts[:, periodic] = -np.rint(delta[:, periodic]/lengths[periodic]).astype(int)
        delta += shifts*lengths
        yield i, delta, np.linalg.norm(delta, axis=1), shifts


def overlap_metrics(packing, lengths, periodic, floor):
    maximum = max(0.0, float(np.max((packing.radius-(packing.position[:, 2]-floor))/packing.radius)))
    scale = min(1.0, float(np.min((packing.position[:, 2]-floor)/packing.radius)))
    for i, _, distance, _ in pair_geometry(packing, lengths, periodic):
        radius_sum = packing.radius[i]+packing.radius[i+1:]
        if np.any(distance <= 0):
            raise ValueError("Coincident sphere centers")
        maximum = max(maximum, float(np.max((radius_sum-distance)/np.minimum(packing.radius[i], packing.radius[i+1:]))))
        scale = min(scale, float(np.min(distance/radius_sum)))
    if scale <= 0:
        raise ValueError("Particle centers must be above the floor")
    return maximum, scale


def height_profile(packing, lengths, edges, contacts=None):
    """Exact sphere volumes inside horizontal slabs divided by A*dz.

    Volumes are additive; tiny DEM overlaps are counted twice. The caller
    must check overlap_metrics. Periodic images do not duplicate volume.
    Coordination counts each pair once at each end and excludes the floor.
    """
    edges = np.asarray(edges, dtype=float)
    area = float(lengths[0]*lengths[1])
    if edges.ndim != 1 or len(edges) < 2 or not np.isfinite(edges).all() or np.any(np.diff(edges) <= 0) or area <= 0:
        raise ValueError("Height bins must increase and the horizontal area must be positive")
    z, radius = packing.position[:, 2], packing.radius
    cuts = np.clip(edges[:, None]-z, -radius, radius)
    primitive = np.pi*(radius**2*cuts-cuts**3/3)
    solid = np.diff(primitive, axis=0).sum(axis=1)
    bins = np.searchsorted(edges, z, side="right")-1
    bins[z == edges[-1]] = len(edges)-2
    degree = coordination(packing, contacts) if contacts is not None else np.zeros(len(z), dtype=int)
    counts = np.array([np.sum(bins == i) for i in range(len(edges)-1)])
    mean_degree = np.array([float(np.mean(degree[bins == i])) if counts[i] else np.nan for i in range(len(counts))])
    return {"z_low": edges[:-1], "z_high": edges[1:], "solid_fraction": solid/(area*np.diff(edges)),
            "particle_count": counts, "coordination": mean_degree}


def coordination(packing, contacts):
    index = {int(pid): i for i, pid in enumerate(packing.ids)}
    degree = np.zeros(len(packing.ids), dtype=int)
    seen = set()
    # Walls do not count: the floor is j = 0 and the wheel parts are j < 0.
    for i, j, sx, sy, sz in zip(*(contacts[k] for k in ("i", "j", "sx", "sy", "sz"))):
        if i not in index or (j > 0 and (j not in index or i >= j)):
            raise ValueError("Contact needs known IDs and i < j (or j <= 0 for a wall)")
        key = (int(i), int(j), int(sx), int(sy), int(sz))
        if key in seen:
            raise ValueError("Duplicate contact")
        seen.add(key)
        if j > 0:
            degree[index[i]] += 1
            degree[index[j]] += 1
    return degree


def statistics(packing, lengths, periodic, floor, contacts=None, bins=20):
    top = float(np.max(packing.position[:, 2]+packing.radius))
    overlap, scale = overlap_metrics(packing, lengths, periodic, floor)
    profile = height_profile(packing, lengths, np.linspace(floor, top, bins+1), contacts)
    result = {"particles": len(packing.ids), "bed_height_m": top-floor,
              "solid_fraction": float(np.sum(4*np.pi/3*packing.radius**3)/(lengths[0]*lengths[1]*(top-floor))),
              "max_overlap_ratio": overlap, "nonoverlap_radius_scale": scale}
    # Bulk removes one maximum diameter at each boundary; may not exist in a thin bed.
    lower, upper = floor+2*float(max(packing.radius)), top-2*float(max(packing.radius))
    result["bulk_bounds_m"] = [lower, upper] if upper > lower else None
    result["bulk_solid_fraction"] = None
    if upper > lower:
        result["bulk_solid_fraction"] = float(height_profile(packing, lengths, [lower, upper])["solid_fraction"][0])
    if contacts is not None:
        degree = coordination(packing, contacts)
        result["mean_coordination"] = float(np.mean(degree))
        bulk = (packing.position[:, 2] >= lower) & (packing.position[:, 2] <= upper)
        result["bulk_coordination"] = float(np.mean(degree[bulk])) if upper > lower and np.any(bulk) else None
        result["rattlers_below_four_contacts"] = int(np.sum(degree < 4))
    return result, profile


def vertical_exposure(packing, lengths, periodic, samples=128):
    """Fraction of each projected upper disk visible to vertical sunlight.

    Deterministic equal-area disk samples; a mesh refinement selector, not a
    replacement for BEACH's photoelectron ray tracing or illumination model.
    """
    if samples < 1:
        raise ValueError("samples must be positive")
    angle = np.arange(samples)*np.pi*(3-np.sqrt(5))
    radial = np.sqrt((np.arange(samples)+0.5)/samples)
    disk = np.column_stack((radial*np.cos(angle), radial*np.sin(angle)))
    exposed = []
    for i, (center, radius) in enumerate(zip(packing.position, packing.radius)):
        xy = center[:2]+radius*disk
        z = center[2]+radius*np.sqrt(1-radial**2)
        offset = xy[:, None, :]-packing.position[None, :, :2]
        for axis in range(2):
            if periodic[axis]:
                offset[:, :, axis] -= np.rint(offset[:, :, axis]/lengths[axis])*lengths[axis]
        inside = packing.radius**2-np.sum(offset**2, axis=2)
        heights = np.where(inside > 0, packing.position[:, 2]+np.sqrt(np.maximum(inside, 0)), -np.inf)
        heights[:, i] = -np.inf
        exposed.append(float(np.mean(np.max(heights, axis=1) < z)))
    return np.asarray(exposed)
