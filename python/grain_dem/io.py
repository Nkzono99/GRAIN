# SPDX-License-Identifier: MPL-2.0
"""CSV and binary snapshot readers. Coordinates and velocities use SI units."""

from dataclasses import dataclass
from pathlib import Path
import csv
import struct

import numpy as np


def run_file(directory, name):
    """Find a current run file, accepting PEM3D names in archived results."""
    directory = Path(directory)
    path = directory / name
    if not path.exists() and name.startswith("grain."):
        legacy = directory / name.replace("grain.", "pem3d.", 1)
        if legacy.is_file():
            return legacy
    return path


@dataclass
class Packing:
    """Sphere state; orientation is (n, 4) body-to-world [qw,qx,qy,qz], or
    None for legacy products that did not record orientation. charge is the
    net particle charge [C], (n,), or None when [tribocharging] was not used.
    """
    ids: np.ndarray
    position: np.ndarray
    radius: np.ndarray
    velocity: np.ndarray
    omega: np.ndarray
    orientation: np.ndarray | None = None
    charge: np.ndarray | None = None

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
        if self.orientation is not None:
            self.orientation = np.asarray(self.orientation, dtype=float)
            q = self.orientation
            if (q.shape != (n, 4) or not np.isfinite(q).all() or np.any(np.abs(q) > 1 + 1e-10)
                    or np.any(np.abs(np.sum(q*q, axis=1) - 1) > 1e-10)):
                raise ValueError("orientation must have shape (n, 4) and contain finite unit quaternions")
        if self.charge is not None:
            self.charge = np.asarray(self.charge, dtype=float)
            if self.charge.shape != (n,) or not np.isfinite(self.charge).all():
                raise ValueError("charge must have shape (n,) and finite values")


def read_particles(path):
    with Path(path).open(newline="") as stream:
        reader = csv.DictReader(stream)
        columns = set(reader.fieldnames or ())
        rows = list(reader)
    try:
        ids = [int(row["id"]) for row in rows]
        vectors = [np.array([[float(row[k]) for k in keys] for row in rows])
                   for keys in (("x", "y", "z"), ("vx", "vy", "vz"), ("wx", "wy", "wz"))]
        keys = ("qw", "qx", "qy", "qz")
        orientation = None
        if columns.intersection(keys):
            if not set(keys) <= columns:
                raise ValueError("Missing quaternion CSV columns; all of qw,qx,qy,qz are required")
            orientation = [[float(row[k]) for k in keys] for row in rows]
        charge = [float(row["charge_c"]) for row in rows] if "charge_c" in columns else None
        return Packing(ids, vectors[0], [float(row["r"]) for row in rows], vectors[1], vectors[2], orientation,
                       charge)
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Invalid GRAIN particles CSV {path}: {exc}") from exc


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


WHEEL_COLUMNS = ("step", "time_s", "x_m", "y_m", "z_m", "vx_m_s", "vz_m_s", "angle_rad", "omega_rad_s", "slip",
                 "fx_n", "fy_n", "fz_n", "torque_x_n_m", "torque_y_n_m", "torque_z_n_m",
                 "fx_mean_n", "fy_mean_n", "fz_mean_n", "torque_x_mean_n_m", "torque_y_mean_n_m",
                 "torque_z_mean_n_m", "contacts", "rim_bottom_z_m", "travel_m")


def read_wheel(path):
    """Return the wheel time series ([output] wheel_file) as named arrays.

    step and contacts are integers; the other columns are SI floats. Forces and
    torques act on the wheel; the driving torque is -torque_y_n_m.
    """
    with Path(path).open(newline="") as stream:
        reader = csv.DictReader(stream)
        if tuple(reader.fieldnames or ()) != WHEEL_COLUMNS:
            raise ValueError(f"Invalid GRAIN wheel CSV {path}: unexpected columns")
        rows = list(reader)
    try:
        result = {k: np.array([int(row[k]) for row in rows], dtype=np.int64) for k in ("step", "contacts")}
        result.update({k: np.array([float(row[k]) for row in rows]) for k in WHEEL_COLUMNS if k not in result})
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid GRAIN wheel CSV {path}: {exc}") from exc
    if any(not np.isfinite(result[k]).all() for k in WHEEL_COLUMNS):
        raise ValueError(f"Non-finite GRAIN wheel CSV {path}")
    return result


def read_snapshot(path):
    """Return (Packing, step, time_s); detect native stream endianness."""
    data = Path(path).read_bytes()
    if len(data) < 36 or data[:12] not in (b"PEM3DSNP0001", b"PEM3DSNP0002", b"PEM3DSNP0003"):
        raise ValueError("Invalid snapshot header")
    has_orientation = data[:12] != b"PEM3DSNP0001"
    has_charge = data[:12] == b"PEM3DSNP0003"
    if data[12:16] == b"\x04\x03\x02\x01":
        endian = "<"
    elif data[12:16] == b"\x01\x02\x03\x04":
        endian = ">"
    else:
        raise ValueError("Invalid snapshot byte-order marker")
    n, step, time = struct.unpack_from(endian + "iqd", data, 16)
    stride = (116 if has_orientation else 84) + (8 if has_charge else 0)
    if n < 1 or step < 0 or not np.isfinite(time) or time < 0 or len(data) != 36 + stride * n:
        raise ValueError("Invalid or truncated snapshot")
    ids = np.frombuffer(data, dtype=endian + "i4", offset=36, count=n)
    values = np.frombuffer(data, dtype=endian + "f8", offset=36 + 4*n)
    radii = values[:n]
    xyz, velocity, omega = (values[n+3*n*i:n+3*n*(i+1)].reshape(n, 3) for i in range(3))
    orientation = values[10*n:14*n].reshape(n, 4) if has_orientation else None
    charge = values[14*n:] if has_charge else None
    return Packing(ids, xyz, radii, velocity, omega, orientation, charge), step, time
