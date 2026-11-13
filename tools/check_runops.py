#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Exercise an installed GRAIN adapter with real runops and a native solver.

Run on a compute node: python tools/check_runops.py NEW_PROJECT /path/to/grain-sim
No Slurm submissions are made. The generated job uses a direct launcher inside
the caller's allocation. Install grain-dem[runops] in this Python environment first.
"""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tomllib

import tomli_w
from grain_dem.runops_adapter import Adapter


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("executable", type=Path)
    args = parser.parse_args()
    root = args.project.resolve()
    executable = args.executable.resolve(strict=True)
    root.mkdir(parents=True, exist_ok=False)

    def runo(*command):
        result = subprocess.run(
            [sys.executable, "-c", "from runops.cli import main; main()", *command],
            cwd=root, capture_output=True, text=True,
        )
        if result.returncode:
            raise RuntimeError(result.stdout + result.stderr)
        print(result.stdout, end="")
        return result.stdout

    runo("init", "grain", "--site", "standard", "--no-install", "--yes")
    path = root / "runops.toml"
    config = tomllib.loads(path.read_text())
    config["simulators"]["grain"].update(
        resolver_mode="local_executable", executable=str(executable),
    )
    config["launchers"]["srun"] = {"kind": "none"}
    path.write_text(tomli_w.dumps(config))
    doctor = runo("doctor")
    assert "entry-point" in doctor, doctor
    for family in (".agents", ".claude"):
        for name in ("grain-case-design", "grain-output-analysis"):
            skill = root / family / "skills" / name / "SKILL.md"
            assert "../grain-references/workflow.md" in skill.read_text()
        assert (root / family / "skills/grain-references/workflow.md").is_file()

    runo("case", "new", "packing30", "--simulator", "grain")
    template = tomllib.loads((root / "cases/packing30/grain.toml").read_text())
    assert template["particles"]["count"] == 30
    # A fast explicit trajectory, so "completed" has unambiguous meaning.
    runo("case", "new", "smoke", "--simulator", "grain")
    (root / "cases/smoke/grain.toml").write_text('''[run]
dt = 0.0001
steps = 5
[particles]
radius = 0.000035
density = 3000.0
positions = [[0.0, 0.0, 0.001]]
angular_velocities = [[0.0, 0.0, 3.0]]
[checkpoint]
interval = 2
''')

    def create(*arguments):
        row = json.loads(runo("new", *arguments, "--why", "adapter integration test", "--json"))[0]
        return row["id"], root / row["run_dir"]

    def execute(directory):
        # Clear the outer job ID only to let this test job write exit.local.
        env = dict(os.environ)
        env.pop("SLURM_JOB_ID", None)
        result = subprocess.run(["bash", "submit/job.sh"], cwd=directory, env=env,
                                capture_output=True, text=True)
        assert result.returncode == 0, result.stdout + result.stderr
        assert (directory / "submit/exit.local").is_file()
        assert not (directory / "input/particles.csv").exists()

    original_id, original = create("smoke")
    execute(original)
    assert Adapter().summarize(original)["status"] == "completed"
    continued_id, continued = create("--from", original_id, "--continue", "--set", "run.steps=10")
    execute(continued)
    assert Adapter().summarize(continued)["status"] == "completed"
    _, full = create("smoke", "--set", "run.steps=10")
    execute(full)
    assert (continued / "work/particles.csv").read_bytes() == (full / "work/particles.csv").read_bytes()
    assert (continued / "input/restart.bin").is_file()
    assert tomllib.loads((continued / "input/grain.toml").read_text())["checkpoint"]["restart"] == "restart.bin"

    from runops.config import load_config
    from runops.manifest import Manifest, RunState
    from runops.ops.sync import sync_run
    from runops.project import Project

    assert Adapter().detect_status(continued) == "completed"
    # Read job.sh's actual exit record, without accessing a scheduler.
    project = Project(load_config(root))
    manifest = Manifest.load(continued / "manifest.toml")
    manifest.job["job_id"] = "local"
    manifest.set_status(RunState.SUBMITTED)
    manifest.set_status(RunState.RUNNING)
    manifest.save()
    from runops.slurm import CommandResult

    def no_scheduler(argv):
        return CommandResult(0, "", "")

    sync_run(project, manifest, runner=no_scheduler)
    assert manifest.status == RunState.COMPLETED, manifest.status
    report = {"project": str(root), "adapter": "entry-point", "skills": 2,
              "continued": continued_id, "restart_matches_uninterrupted": True,
              "status": manifest.status.value}
    (root / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
