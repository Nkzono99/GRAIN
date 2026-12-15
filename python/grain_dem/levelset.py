# SPDX-License-Identifier: MPL-2.0
"""Level-set rigid-body shapes (GRAINLS1): a signed distance grid and surface nodes.

A level-set body is described in its own frame (mass centre at the origin, principal axes along x, y, z,
equivalent-volume radius 1), exactly like a GRAINCLUMP1 clump. GRAIN scales it by the body radius.

    phi     signed distance to the surface on a regular grid (negative inside), float32
    nodes   points on the surface, roughly ``spacing`` apart; contact candidates are the nodes of one
            body that lie inside (or within a margin of) the other body's phi

File layout (little endian, Fortran order for the grid, x fastest):
    8 bytes  b"GRAINLS1"
    4 int32  nx, ny, nz, nnode
    10 float64 volume, Ixx, Iyy, Izz (principal, density 1), bound, origin x, y, z, pitch, spacing
    nx*ny*nz float32 phi
    3*nnode float64 node coordinates (x, y, z of node 1, then node 2, ...)

Building needs scipy (``pip install grain-dem[shapes]``); reading needs numpy only.
"""
from __future__ import annotations

import math
import struct
from pathlib import Path

import numpy as np

MAGIC = b"GRAINLS1"
_HEADER = struct.Struct("<8s4i10d")


def read_obj(path):
    """Vertices (n, 3) and triangles (m, 3, 0-based) of an OBJ file (polygons are fanned)."""
    vertices, faces = [], []
    with open(path) as f:
        for line in f:
            if line.startswith("v "):
                vertices.append([float(t) for t in line.split()[1:4]])
            elif line.startswith("f "):
                idx = [int(t.split("/")[0]) for t in line.split()[1:]]
                idx = [i - 1 if i > 0 else len(vertices) + i for i in idx]
                for k in range(1, len(idx) - 1):
                    faces.append([idx[0], idx[k], idx[k + 1]])
    return np.asarray(vertices, float), np.asarray(faces, np.int64)


def check_closed(faces):
    """True if every directed edge appears once and its reverse once (closed, consistently oriented)."""
    e = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    n = int(faces.max()) + 1
    directed = e[:, 0] * n + e[:, 1]
    reverse = e[:, 1] * n + e[:, 0]
    if np.unique(directed).size != directed.size:
        return False
    return bool(np.all(np.isin(reverse, directed)))


def mass_properties(vertices, faces):
    """Volume, centroid and inertia tensor about the centroid (density 1) of a closed outward mesh."""
    a, b, c = (vertices[faces[:, k]] for k in range(3))
    v6 = np.einsum("ij,ij->i", a, np.cross(b, c))       # 6 x signed tetra volume with the origin
    volume = v6.sum() / 6
    centroid = ((a + b + c) * v6[:, None]).sum(0) / (24 * volume)
    # Second moments of the tetrahedra (origin, a, b, c): Tonon (2004) canonical form.
    def s(p, q):
        return (2 * (a[:, p] * a[:, q] + b[:, p] * b[:, q] + c[:, p] * c[:, q])
                + a[:, p] * b[:, q] + a[:, q] * b[:, p] + a[:, p] * c[:, q] + a[:, q] * c[:, p]
                + b[:, p] * c[:, q] + b[:, q] * c[:, p])
    m = np.empty((3, 3))
    for p in range(3):
        for q in range(3):
            m[p, q] = (v6 * s(p, q)).sum() / 120.0
    m -= volume * np.outer(centroid, centroid)          # about the centroid
    inertia = np.trace(m) * np.eye(3) - m
    return float(volume), centroid, inertia


def point_triangle_distance(p, a, b, c):
    """Exact distance from points p (n, 3) to triangles (a, b, c) (n, 3) each (Ericson, closest point)."""
    return _triangle_distances(*(np.ascontiguousarray(q.T) for q in (p, a, b, c)))


def _triangle_distances(p, a, b, c):
    # One contiguous vector per coordinate for long batches.
    ab, ac, ap = b - a, c - a, p - a
    d1, d2 = np.einsum("ij,ij->j", ab, ap), np.einsum("ij,ij->j", ac, ap)
    bp = p - b
    d3, d4 = np.einsum("ij,ij->j", ab, bp), np.einsum("ij,ij->j", ac, bp)
    cp = p - c
    d5, d6 = np.einsum("ij,ij->j", ab, cp), np.einsum("ij,ij->j", ac, cp)
    vc = d1 * d4 - d3 * d2
    vb = d5 * d2 - d1 * d6
    va = d3 * d6 - d5 * d4
    tiny = 1e-300
    # Start with the face projection. Apply the edge and vertex cases in
    # reverse priority so that shared boundaries keep Ericson's first match.
    # copyto writes the columns in place without two masked gathers per region.
    denom = va + vb + vc
    denom = np.where(np.abs(denom) > tiny, denom, tiny)
    v, w = vb / denom, vc / denom
    out = a + v * ab + w * ac

    def put(mask, q):
        np.copyto(out, q, where=mask)

    bc = (d4 - d3) + (d5 - d6)
    w = (d4 - d3) / np.where(np.abs(bc) > tiny, bc, tiny)
    put((va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0), b + w * (c - b))
    w = d2 / np.where(np.abs(d2 - d6) > tiny, d2 - d6, tiny)
    put((vb <= 0) & (d2 >= 0) & (d6 <= 0), a + w * ac)
    put((d6 >= 0) & (d5 <= d6), c)
    v = d1 / np.where(np.abs(d1 - d3) > tiny, d1 - d3, tiny)
    put((vc <= 0) & (d1 >= 0) & (d3 <= 0), a + v * ab)
    put((d3 >= 0) & (d4 <= d3), b)
    put((d1 <= 0) & (d2 <= 0), a)
    return np.linalg.norm(p - out, axis=0)


def inside_grid(vertices, faces, origin, pitch, shape):
    """Inside/outside of every grid point by the parity of crossings of a +z ray (closed mesh)."""
    nx, ny, nz = shape
    # Offset the columns by an irrational fraction of the pitch so no ray hits an edge or vertex exactly.
    ox = origin[0] + pitch * 1e-6 * math.sqrt(2)
    oy = origin[1] + pitch * 1e-6 * math.sqrt(3)
    a, b, c = (vertices[faces[:, k]] for k in range(3))
    lo = np.minimum(np.minimum(a, b), c)
    hi = np.maximum(np.maximum(a, b), c)
    i0 = np.ceil((lo[:, 0] - ox) / pitch).astype(int)
    i1 = np.floor((hi[:, 0] - ox) / pitch).astype(int)
    j0 = np.ceil((lo[:, 1] - oy) / pitch).astype(int)
    j1 = np.floor((hi[:, 1] - oy) / pitch).astype(int)
    count = np.zeros((nx, ny, nz + 1), np.int32)
    span_i, span_j = np.maximum(i1 - i0 + 1, 0), np.maximum(j1 - j0 + 1, 0)
    for di in range(int(span_i.max(initial=0))):
        for dj in range(int(span_j.max(initial=0))):
            t = np.nonzero((di < span_i) & (dj < span_j))[0]
            if t.size == 0:
                continue
            ci, cj = i0[t] + di, j0[t] + dj
            px, py = ox + ci * pitch, oy + cj * pitch
            ax, ay, bx, by, cx, cy = a[t, 0], a[t, 1], b[t, 0], b[t, 1], c[t, 0], c[t, 1]
            det = (bx - ax) * (cy - ay) - (cx - ax) * (by - ay)
            ok = np.abs(det) > 1e-300
            det = np.where(ok, det, 1.0)
            u = ((bx - px) * (cy - py) - (cx - px) * (by - py)) / det
            v = ((cx - px) * (ay - py) - (ax - px) * (cy - py)) / det
            w = 1 - u - v
            hit = ok & (u >= 0) & (v >= 0) & (w >= 0) & (ci >= 0) & (ci < nx) & (cj >= 0) & (cj < ny)
            z = u * a[t, 2] + v * b[t, 2] + w * c[t, 2]
            k = np.clip(np.ceil((z - origin[2]) / pitch).astype(int), 0, nz)
            np.add.at(count, (ci[hit], cj[hit], k[hit]), 1)
    np.cumsum(count, axis=2, dtype=np.int32, out=count)
    np.bitwise_and(count, 1, out=count)
    return count[:, :, :nz].astype(bool)


def unsigned_distance(vertices, faces, points, k=8, chunk=8192):
    """Distance from points to the mesh, exact against the k triangles with the nearest centroids."""
    out = np.empty(len(points))
    _mesh_query(vertices, faces, k)(points, out, chunk)
    return out


def _mesh_query(vertices, faces, k):
    """Build one triangle index for all chunks or grid planes."""
    from scipy.spatial import cKDTree
    a, b, c = (vertices[faces[:, j]] for j in range(3))
    k = min(k, len(faces))
    if k < 1:
        raise ValueError("distance evaluation needs at least one triangle")
    tree = cKDTree((a + b + c) / 3)
    a, b, c = (np.ascontiguousarray(v.T) for v in (a, b, c))

    def query(points, out, chunk=8192):
        for s in range(0, len(points), chunk):
            p = points[s:s + chunk]
            _, idx = tree.query(p, k=k)
            if k == 1:
                idx = idx[:, None]
            best = np.full(len(p), np.inf)
            p = np.ascontiguousarray(p.T)
            for j in range(k):
                t = idx[:, j]
                d = _triangle_distances(p, a.take(t, axis=1), b.take(t, axis=1), c.take(t, axis=1))
                best = np.minimum(best, d)
            out[s:s + chunk] = best

    return query


def surface_nodes(vertices, faces, spacing, seed=0):
    """Points on the surface about ``spacing`` apart: area-weighted samples thinned to one per voxel."""
    a, b, c = (vertices[faces[:, k]] for k in range(3))
    area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
    rng = np.random.default_rng(seed)
    n = int(math.ceil(20 * area.sum() / spacing ** 2))
    t = rng.choice(len(faces), size=n, p=area / area.sum())
    # Keep the draw order independent of the block size. Only materialise
    # coordinates for one block at a time, then for the retained samples.
    s = np.sqrt(rng.random(n))
    r = rng.random(n)

    def points(index):
        i = t[index]
        u, v = s[index, None], r[index, None]
        return (1 - u) * a[i] + (u * (1 - v)) * b[i] + (u * v) * c[i]

    # Flatten each integer voxel triplet to a unique key without allocating
    # the voxel grid. Pad both ends for rounding at triangle boundaries.
    lo = np.floor(vertices.min(axis=0) / spacing).astype(np.int64) - 1
    size = np.floor(vertices.max(axis=0) / spacing).astype(np.int64) + 2 - lo
    if math.prod(map(int, size)) > np.iinfo(np.intp).max:
        # Widely separated mesh components can exceed the flat index range.
        cells = np.floor(points(slice(None)) / spacing).astype(np.int64)
        _, first = np.unique(cells, axis=0, return_index=True)
    else:
        keys = np.empty(n, np.intp)
        block_size = 65536
        for start in range(0, n, block_size):
            block = slice(start, start + block_size)
            cells = np.floor(points(block) / spacing).astype(np.int64) - lo
            keys[block] = np.ravel_multi_index(cells.T, size)
        _, first = np.unique(keys, return_index=True)
    return points(np.sort(first)), float(area.sum())


def build(vertices, faces, *, pitch=0.02, margin=0.1, spacing=0.05, seed=0, k=8):
    """Level-set shape from a closed mesh already in the body frame (mass centre, principal axes, r_eq = 1)."""
    if not check_closed(faces):
        raise ValueError("mesh is not closed and consistently oriented")
    volume, centroid, tensor = mass_properties(vertices, faces)
    if volume <= 0:
        raise ValueError("mesh has inward normals (negative volume)")
    lo, hi = vertices.min(0) - margin, vertices.max(0) + margin
    shape = tuple(int(math.ceil((hi[d] - lo[d]) / pitch)) + 1 for d in range(3))
    axes = [lo[d] + pitch * np.arange(shape[d]) for d in range(3)]
    # Stream one xy plane at a time. Keep the precision of the triangle
    # distances until writing the float32 samples, in x-fastest order.
    nx, ny, nz = shape
    plane = np.empty((ny, nx, 3))
    plane[..., 0] = axes[0]
    plane[..., 1] = axes[1][:, None]
    phi = np.empty((nz, ny, nx), dtype=np.float32)
    query = _mesh_query(vertices, faces, k)
    for z, layer in zip(axes[2], phi):
        plane[..., 2] = z
        query(plane.reshape(-1, 3), layer.ravel())
    phi = phi.T
    inside = inside_grid(vertices, faces, lo, pitch, shape)
    np.negative(phi, out=phi, where=inside)
    nodes, area = surface_nodes(vertices, faces, spacing, seed=seed)
    return {
        "phi": phi, "origin": lo, "pitch": float(pitch), "spacing": float(spacing),
        "nodes": nodes, "volume": volume, "inertia": np.diag(tensor).copy(), "inertia_tensor": tensor,
        "centroid": centroid, "bound": float(np.linalg.norm(vertices, axis=1).max()), "area": area,
        "grid_volume": float(inside.sum() * pitch ** 3),
    }


def sphere(*, pitch=0.02, margin=0.1, spacing=0.05, seed=0):
    """Analytic unit sphere (equivalent radius 1) for tests: exact phi = |x| - 1."""
    lo = np.full(3, -1 - margin)
    n = int(math.ceil((2 + 2 * margin) / pitch)) + 1
    ax = lo[0] + pitch * np.arange(n)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    phi = np.sqrt(X ** 2 + Y ** 2 + Z ** 2) - 1
    # Fibonacci points: nearly uniform with the requested spacing.
    count = int(math.ceil(4 * math.pi / spacing ** 2))
    i = np.arange(count) + 0.5
    zz = 1 - 2 * i / count
    th = math.pi * (1 + 5 ** 0.5) * i
    rr = np.sqrt(1 - zz ** 2)
    nodes = np.stack([rr * np.cos(th), rr * np.sin(th), zz], axis=1)
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))       # avoid aligning nodes with the grid
    nodes = nodes @ q.T
    v = 4 * math.pi / 3
    return {"phi": phi.astype(np.float32), "origin": lo, "pitch": float(pitch), "spacing": float(spacing),
            "nodes": nodes, "volume": v, "inertia": np.full(3, 0.4 * v), "bound": 1.0}


def write(path, shape):
    phi = np.asarray(shape["phi"], np.float32)
    nodes = np.asarray(shape["nodes"], float)
    head = _HEADER.pack(MAGIC, *phi.shape, len(nodes), shape["volume"], *shape["inertia"], shape["bound"],
                        *shape["origin"], shape["pitch"], shape["spacing"])
    with open(path, "wb") as f:
        f.write(head)
        f.write(phi.astype("<f4").tobytes(order="F"))
        f.write(nodes.astype("<f8").tobytes(order="C"))


def read(path):
    data = Path(path).read_bytes()
    magic, nx, ny, nz, nn, volume, i1, i2, i3, bound, o1, o2, o3, pitch, spacing = _HEADER.unpack_from(data)
    if magic != MAGIC:
        raise ValueError(f"{path}: not a GRAINLS1 file")
    off = _HEADER.size
    phi = np.frombuffer(data, "<f4", nx * ny * nz, off).reshape((nx, ny, nz), order="F")
    off += 4 * nx * ny * nz
    nodes = np.frombuffer(data, "<f8", 3 * nn, off).reshape((nn, 3))
    return {"phi": phi, "nodes": nodes, "volume": volume, "inertia": np.array([i1, i2, i3]), "bound": bound,
            "origin": np.array([o1, o2, o3]), "pitch": pitch, "spacing": spacing}


def is_levelset(path):
    with open(path, "rb") as f:
        return f.read(8) == MAGIC


def from_library(model_dir, **kw):
    """Build from a regolith library model (particle_unit.obj, already in the body frame)."""
    v, f = read_obj(Path(model_dir) / "particle_unit.obj")
    return build(v, f, **kw)


def _build_one(task):
    import hashlib
    source, target, kw = task
    shape = from_library(source, **kw)
    write(target, shape)
    clump = (Path(source) / "particle.clump").read_text().split("\n")[2].split()
    return {"model": Path(source).name, "file": Path(target).name,
            "sha256": hashlib.sha256(Path(target).read_bytes()).hexdigest(),
            "source_sha256": hashlib.sha256((Path(source) / "particle_unit.obj").read_bytes()).hexdigest(),
            "grid": list(shape["phi"].shape), "nodes": int(len(shape["nodes"])), "bound": shape["bound"],
            "volume": shape["volume"], "grid_volume": shape["grid_volume"], "inertia": list(shape["inertia"]),
            "clump_volume": float(clump[0]), "clump_inertia": [float(x) for x in clump[1:4]]}


def build_library(output, model="all", *, pitch=0.02, margin=0.1, spacing=0.05, processes=1):
    """Write <model>.levelset for bundled regolith models and a levelset.json manifest."""
    import json
    from importlib.metadata import PackageNotFoundError, version
    from .regolith import catalog, resources
    names = [e["directory"] for e in catalog()]
    if model != "all":
        if model not in names:
            raise ValueError(f"Unknown bundled model: {model}")
        names = [model]
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    kw = dict(pitch=pitch, margin=margin, spacing=spacing)
    tasks = [(str(resources().joinpath(n)), str(output / f"{n}.levelset"), kw) for n in names]
    if processes > 1:
        from multiprocessing import Pool
        with Pool(min(processes, len(tasks))) as pool:
            records = pool.map(_build_one, tasks, chunksize=1)
    else:
        records = [_build_one(t) for t in tasks]
    try:
        grain_version = version("grain-dem")
    except PackageNotFoundError:
        grain_version = "unknown"
    manifest = {"format": "GRAINLS1", "grain_dem": grain_version, "parameters": kw,
                "frame": "mass centre, principal axes, equivalent-volume radius 1 (as particle.clump)",
                "source": "particle_unit.obj of the bundled Apollo 11 models (NIST mds2-3043)",
                "models": records}
    (output / "levelset.json").write_text(json.dumps(manifest, indent=1))
    return output
