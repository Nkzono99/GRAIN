# SPDX-License-Identifier: MPL-2.0
"""Optional runops adapter. All solver settings are frozen in input/grain.toml.

The Fortran solver resolves paths relative to the TOML, not the job directory.
runops helpers are imported only by input-rendering hooks.
"""

from __future__ import annotations

import copy
import csv
import hashlib
import json
from pathlib import Path
import shutil
import struct
import tomllib
from typing import Any

from .io import run_file

INPUT = "input/grain.toml"
RESTART = "input/restart.bin"
RESTART_NOTE = "input/restart_source.json"
OUTPUTS = {
    "particles_file": "particles.csv",
    "contacts_file": "contacts.csv",
    "summary_file": "summary.json",
    "diagnostics_file": "diagnostics.csv",
}


def _config(run_dir: Path) -> dict[str, Any]:
    return tomllib.loads(run_file(run_dir / "input", "grain.toml").read_text(encoding="utf-8"))


def _summary(run_dir: Path) -> dict[str, Any]:
    try:
        value = json.loads((run_dir / "work/summary.json").read_text(encoding="utf-8"))
        return value if isinstance(value, dict) else {}
    except (OSError, ValueError):
        return {}


def _physics(config: dict[str, Any]) -> dict[str, Any]:
    value = copy.deepcopy(config)
    value.pop("output", None)
    value.pop("checkpoint", None)
    value.get("run", {}).pop("steps", None)
    return value


def _checkpoint_step(path: Path) -> int:
    """Read only native v4 metadata; the solver verifies the full checksum/state."""
    with path.open("rb") as stream:
        header = stream.read(16)
        if len(header) != 16 or header[:12].rstrip(b" ") != b"PEM3DCK0004":
            raise ValueError(f"{path}: expected a native GRAIN v4 checkpoint")
        length = struct.unpack("=i", header[12:])[0]
        if not 0 < length <= 1024 * 1024 or path.stat().st_size < 16 + length + 16:
            raise ValueError(f"{path}: truncated or incompatible checkpoint header")
        stream.seek(length, 1)
        step = struct.unpack("=q", stream.read(8))[0]
    if step < 0:
        raise ValueError(f"{path}: invalid checkpoint step")
    return step


def _freeze_restart(source: Path, run_dir: Path) -> list[str]:
    source = source.resolve(strict=True)
    destination = run_dir / RESTART
    if source != destination.resolve():
        shutil.copyfile(source, destination)
    # An active solver can atomically replace the source checkpoint. Describe
    # the frozen copy, so its recorded step and digest refer to the same state.
    step = _checkpoint_step(destination)
    with destination.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    (run_dir / RESTART_NOTE).write_text(
        json.dumps({"source": str(source), "step": step, "sha256": digest}, indent=2) + "\n",
        encoding="utf-8",
    )
    return [RESTART, RESTART_NOTE]


class Adapter:
    """DEM runs, convergence, progress and self-contained continuation."""

    name = "grain"

    def render_inputs(self, params: dict[str, Any], run_dir: Path) -> list[str]:
        from runops.adapters import toml_override

        path = run_dir / INPUT
        legacy = run_file(path.parent, path.name)
        if legacy != path:
            legacy.rename(path)
        if not path.is_file():
            raise ValueError("case must contain grain.toml; create it with grain init")
        config = toml_override(path, params)
        output = config.get("output", {})
        updates = {f"output.{key}": f"../work/{value}" for key, value in OUTPUTS.items()}
        if "snapshot_prefix" in output or "snapshot_interval" in output:
            updates["output.snapshot_prefix"] = "../work/snapshots/snapshot-"
        particles = config.get("particles", {})
        # Rigid clumps have no checkpoint format yet and reject [checkpoint].
        if "shape_file" not in particles and "shape_files" not in particles:
            updates["checkpoint.file"] = "../work/checkpoint.bin"
        written = [INPUT]
        restart = config.get("checkpoint", {}).get("restart")
        if restart:
            written += _freeze_restart(path.parent / restart, run_dir)
            updates["checkpoint.restart"] = "restart.bin"
        toml_override(path, updates)
        (run_dir / "work/snapshots").mkdir(parents=True, exist_ok=True)
        return written

    def build_command(self, runtime: Any, run_dir: Path) -> list[str]:
        executable = str(runtime.executable)
        input_path = run_file(run_dir / "input", "grain.toml").relative_to(run_dir)
        return [executable if executable not in ("", ".") else "grain-sim", str(input_path)]

    def detect_status(self, run_dir: Path) -> str:
        summary = _summary(run_dir)
        if not (run_dir / "work/particles.csv").is_file():
            return "failed"
        try:
            config = _config(run_dir)
            steps = summary["steps"]
            limit = config["run"]["steps"]
            if not isinstance(steps, int) or isinstance(steps, bool) or not 0 <= steps <= limit:
                return "failed"
            if "deposition" not in config:
                ok = summary.get("status") == "completed" and steps == limit
            else:
                scope = config["deposition"].get("kinetic_scope", "total")
                expected = "geometry_converged" if scope == "translation" else "converged"
                ok = summary.get("status") == expected
            return "completed" if ok else "failed"
        except (OSError, KeyError, TypeError, ValueError):
            return "failed"

    def case_template(self) -> dict[str, str]:
        template = Path(__file__).parent / "templates/packing30.toml"
        return {"grain.toml": template.read_text(encoding="utf-8")}

    def agent_context_dir(self) -> Path:
        return Path(__file__).parent / "agent_context"

    def keep_patterns(self) -> list[str]:
        return [*OUTPUTS.values(), "checkpoint.bin", "*.out", "*.err", "stdout.*", "stderr.*"]

    def job_prelude(self, run_dir: Path) -> list[str]:
        # Preserve the guard for older executables, which cannot detect MPI launches.
        return [
            'if [ "${SLURM_NTASKS:-1}" -ne 1 ] && [ "${GRAIN_MPI_RUN:-0}" != 1 ]; then',
            '    echo "GRAIN requires one process unless an MPI build is selected with GRAIN_MPI_RUN=1." >&2',
            "    exit 2",
            "fi",
            "mkdir -p work/snapshots",
        ]

    def summarize(self, run_dir: Path) -> dict[str, Any]:
        summary = _summary(run_dir)
        return {**summary, "solver_status": summary.get("status", "missing"),
                "status": self.detect_status(run_dir)}

    def progress(self, run_dir: Path) -> dict[str, Any] | None:
        try:
            config = _config(run_dir)
            total = int(config["run"]["steps"])
            note = run_dir / RESTART_NOTE
            start = json.loads(note.read_text())["step"] if note.is_file() else 0
            done = _summary(run_dir).get("steps")
            if done is None:
                path = run_dir / "work/diagnostics.csv"
                with path.open("rb") as stream:
                    header = stream.readline().decode().strip().split(",")
                    body_start = stream.tell()
                    offset = max(body_start, path.stat().st_size - 65536)
                    stream.seek(offset)
                    if offset > body_start:
                        stream.readline()  # omit a partial first row in the bounded tail
                    tail = stream.read().decode(errors="replace")
                # A running process can leave an incomplete last line.
                lines = tail[:tail.rfind("\n")].splitlines() if "\n" in tail else []
                done = None
                for row in reversed(list(csv.reader(lines))):
                    if len(row) == len(header):
                        try:
                            done = int(row[header.index("step")])
                            break
                        except ValueError:
                            continue
            if done is None or not start <= done <= total:
                return None
            return {"done": done, "total": total, "unit": "step", "start": start}
        except (OSError, KeyError, TypeError, ValueError):
            return None

    def extend_inputs(self, src_run: Path, run_dir: Path, params: dict[str, Any]) -> list[str]:
        from runops.adapters import toml_override

        original = _config(src_run)
        current = _config(run_dir)
        if _physics(original) != _physics(current):
            raise ValueError("continuation may change run.steps and output/checkpoint settings only; keep physics, seed and dt unchanged")
        particles = original.get("particles", {})
        if "shape_file" in particles or "shape_files" in particles:
            raise ValueError("rigid clumps have no checkpoint; continue by running again with more run.steps")
        source = src_run / "work/checkpoint.bin"
        if not source.is_file():
            raise ValueError(f"{src_run}: no GRAIN checkpoint in work/checkpoint.bin")
        written = _freeze_restart(source, run_dir)
        step = _checkpoint_step(run_dir / RESTART)
        if current["run"]["steps"] <= step:
            raise ValueError(f"run.steps is cumulative and must exceed checkpoint step {step}")
        toml_override(run_dir / INPUT, {"checkpoint.restart": "restart.bin"})
        return [INPUT, *written]
