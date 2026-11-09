"""CSV and binary snapshot readers. Coordinates and velocities use SI units."""

from dataclasses import dataclass
from pathlib import Path
import csv
import struct

import numpy as np


@dataclass
class Packing:
    ids: np.ndarray
    position: np.ndarray
    radius: np.ndarray
    velocity: np.ndarray
    omega: np.ndarray

    def __post_init__(self):
        ids = np.asarray(self.ids)
        if (ids.ndim != 1 or ids.size == 0 or ids.dtype.kind not in "iu"
                or np.any(ids <= 0) or np.any(ids > np.iinfo(np.int64).max)):
            raise ValueError("Particle IDs must be nonempty, unique positive integers")
        self.ids = ids.astype(np.int64)
        self.position = np.asarray(self.position, dtype=float)
        self.radius = np.asarray(self.radius, dtype=float)
        self.velocity = np.asarray(self.velocity, dtype=float)
        self.omega = np.asarray(self.omega, dtype=float)
        n = len(self.ids)
        if len(set(self.ids)) != n:
            raise ValueError("Particle IDs must be nonempty, unique positive integers")
        for name in ("position", "velocity", "omega"):
            values = getattr(self, name)
            if values.shape != (n, 3) or not np.isfinite(values).all():
                raise ValueError(f"{name} must have shape (n, 3) and finite values")
        if self.radius.shape != (n,) or not np.isfinite(self.radius).all() or np.any(self.radius <= 0):
            raise ValueError("Radii must be finite and positive")


def read_particles(path):
    with Path(path).open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    try:
        ids = [int(row["id"]) for row in rows]
        vectors = [np.array([[float(row[k]) for k in keys] for row in rows])
                   for keys in (("x", "y", "z"), ("vx", "vy", "vz"), ("wx", "wy", "wz"))]
        return Packing(ids, vectors[0], [float(row["r"]) for row in rows], vectors[1], vectors[2])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Invalid PEM3D particles CSV {path}: {exc}") from exc


def read_contacts(path):
    """Return named arrays, including an empty array for a header-only file."""
    integer_keys = ("i", "j", "sx", "sy", "sz")
    real_keys = ("nx", "ny", "nz", "overlap", "fn", "ftx", "fty", "ftz")
    with Path(path).open(newline="") as stream:
        reader = csv.DictReader(stream)
        if not set(integer_keys + real_keys) <= set(reader.fieldnames or ()):
            raise ValueError("Missing contact CSV columns")
        rows = list(reader)
    result = {k: np.array([int(row[k]) for row in rows], dtype=np.int64) for k in integer_keys}
    result.update({k: np.array([float(row[k]) for row in rows]) for k in real_keys})
    if any(not np.isfinite(result[k]).all() for k in real_keys):
        raise ValueError("Non-finite contact CSV")
    return result


def read_snapshot(path):
    """Return (Packing, step, time_s); detect native stream endianness."""
    data = Path(path).read_bytes()
    if len(data) < 36 or data[:12] != b"PEM3DSNP0001":
        raise ValueError("Invalid snapshot header")
    if data[12:16] == b"\x04\x03\x02\x01":
        endian = "<"
    elif data[12:16] == b"\x01\x02\x03\x04":
        endian = ">"
    else:
        raise ValueError("Invalid snapshot byte-order marker")
    n, step, time = struct.unpack_from(endian + "iqd", data, 16)
    if n < 1 or step < 0 or not np.isfinite(time) or len(data) != 36 + 84 * n:
        raise ValueError("Invalid or truncated snapshot")
    ids = np.frombuffer(data, dtype=endian + "i4", offset=36, count=n)
    values = np.frombuffer(data, dtype=endian + "f8", offset=36 + 4*n)
    radii = values[:n]
    xyz, velocity, omega = (values[n+3*n*i:n+3*n*(i+1)].reshape(n, 3) for i in range(3))
    return Packing(ids, xyz, radii, velocity, omega), step, time
