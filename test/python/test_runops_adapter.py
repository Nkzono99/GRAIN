# SPDX-License-Identifier: MPL-2.0
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import tomllib
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from grain_dem.cli import main, _runner
from grain_dem.runops_adapter import Adapter, _checkpoint_step

try:
    import runops.adapters
except ImportError:
    HAS_RUNOPS = False
else:
    HAS_RUNOPS = True

EXECUTABLE = os.environ.get("GRAIN_TEST_EXECUTABLE", "")
EXPLICIT = '''[run]
dt = 0.0001
steps = 5
[particles]
radius = 0.000035
density = 3000.0
positions = [[0.0, 0.0, 0.001]]
angular_velocities = [[0.0, 0.0, 3.0]]
[output]
snapshot_prefix = "snapshot-"
snapshot_interval = 2
[checkpoint]
interval = 2
'''


class RunopsAdapter(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.adapter = Adapter()
        self.run = self.make_run("run")

    def make_run(self, name, config=EXPLICIT):
        run = self.root / name
        (run / "input").mkdir(parents=True)
        (run / "work").mkdir()
        (run / "input/grain.toml").write_text(config)
        return run

    def summary(self, value):
        (self.run / "work/summary.json").write_text(json.dumps(value))
        (self.run / "work/particles.csv").write_text("id,x,y,z,r,vx,vy,vz,wx,wy,wz,qw,qx,qy,qz\n")

    def test_status_requires_completion_and_correct_stopping_scope(self):
        self.assertEqual(self.adapter.detect_status(self.run), "failed")
        for status, step, expected in [("completed", 5, "completed"), ("completed", 4, "failed"),
                                       ("max_steps", 5, "failed"), ("converged", 5, "failed")]:
            self.summary({"status": status, "steps": step})
            self.assertEqual(self.adapter.detect_status(self.run), expected)
        (self.run / "input/grain.toml").write_text(self.adapter.case_template()["grain.toml"])
        self.summary({"status": "geometry_converged", "steps": 100})
        self.assertEqual(self.adapter.detect_status(self.run), "completed")
        self.assertEqual(json.loads((self.run / "work/summary.json").read_text())["status"], "geometry_converged")
        self.summary({"status": "converged", "steps": 100})
        self.assertEqual(self.adapter.detect_status(self.run), "failed")
        self.summary({"status": "max_steps", "steps": 7000000})
        self.assertEqual(self.adapter.detect_status(self.run), "failed")
        (self.run / "work/summary.json").write_text('{"status":')
        self.assertEqual(self.adapter.detect_status(self.run), "failed")

    def test_progress_ignores_partial_rows_and_reports_resume_origin(self):
        path = self.run / "work/diagnostics.csv"
        path.write_text("step,time_s,n\n1,0.0001,1\n2,0.0002,1\n3,0.00")
        self.assertEqual(self.adapter.progress(self.run), {"done": 2, "total": 5, "unit": "step", "start": 0})
        (self.run / "input/restart_source.json").write_text('{"step": 1}')
        self.assertEqual(self.adapter.progress(self.run)["start"], 1)

    def test_native_command_and_single_process_guard(self):
        self.assertEqual(self.adapter.build_command(SimpleNamespace(executable=Path("/a b/grain-sim")), self.run),
                         ["/a b/grain-sim", "input/grain.toml"])
        command = ["bash", "-c", "\n".join(self.adapter.job_prelude(self.run))]
        env = {**os.environ, "SLURM_NTASKS": "2", "GRAIN_MPI_RUN": "0"}
        result = subprocess.run(command, cwd=self.run, env=env, capture_output=True)
        self.assertEqual(result.returncode, 2)
        self.assertIn(b"GRAIN requires one process", result.stderr)
        result = subprocess.run(command, cwd=self.run, env={**env, "GRAIN_MPI_RUN": "1"}, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr.decode())

    def test_bundled_skills_have_resolvable_references(self):
        context = self.adapter.agent_context_dir()
        for skill in ("grain-case-design", "grain-output-analysis"):
            text = (context / "skills" / skill / "SKILL.md").read_text()
            self.assertIn(f"name: {skill}", text)
            self.assertTrue((context / "skills" / skill / "../../references/workflow.md").is_file())

    @unittest.skipUnless(HAS_RUNOPS, "optional runops dependency not installed")
    def test_render_freezes_parameters_and_toml_relative_outputs(self):
        self.adapter.render_inputs({"run.steps": 9, "particles.positions[0][2]": 0.002}, self.run)
        text = (self.run / "input/grain.toml").read_text()
        config = tomllib.loads(text)
        self.assertEqual(config["run"]["steps"], 9)
        self.assertEqual(config["particles"]["positions"][0][2], 0.002)
        self.assertEqual(config["output"]["particles_file"], "../work/particles.csv")
        self.assertEqual(config["checkpoint"]["file"], "../work/checkpoint.bin")
        self.assertTrue((self.run / "work/snapshots").is_dir())
        self.assertNotIn(str(self.run), text)

    @unittest.skipUnless(HAS_RUNOPS, "optional runops dependency not installed")
    def test_render_redirects_the_wheel_file_only_for_wheel_runs(self):
        self.adapter.render_inputs({}, self.run)
        self.assertNotIn("wheel_file", tomllib.loads((self.run / "input/grain.toml").read_text())["output"])
        wheel = self.make_run("wheel", EXPLICIT + "[wheel]\nradius = 0.001\n")
        self.adapter.render_inputs({}, wheel)
        config = tomllib.loads((wheel / "input/grain.toml").read_text())
        self.assertEqual(config["output"]["wheel_file"], "../work/wheel.csv")
        self.assertIn("wheel.csv", self.adapter.keep_patterns())

    @unittest.skipUnless(HAS_RUNOPS, "optional runops dependency not installed")
    def test_render_sets_checkpoint_for_rigid_clumps(self):
        clump = self.make_run("clump", EXPLICIT.replace("[checkpoint]\ninterval = 2\n", "").replace(
            "density = 3000.0\n", 'density = 3000.0\nshape_file = "shape.clump"\n'))
        self.adapter.render_inputs({}, clump)
        config = tomllib.loads((clump / "input/grain.toml").read_text())
        self.assertEqual(config["checkpoint"]["file"], "../work/checkpoint.bin")
        self.assertEqual(config["particles"]["shape_file"], "shape.clump")
        self.assertEqual(config["output"]["particles_file"], "../work/particles.csv")

    @unittest.skipUnless(HAS_RUNOPS and EXECUTABLE, "set GRAIN_TEST_EXECUTABLE and install runops")
    def test_solver_restart_survives_source_removal_and_run_move(self):
        def execute(run):
            result = subprocess.run([EXECUTABLE, "input/grain.toml"], cwd=run, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

        self.adapter.render_inputs({}, self.run)
        execute(self.run)
        self.assertEqual(self.adapter.detect_status(self.run), "completed")
        self.assertEqual(_checkpoint_step(self.run / "work/checkpoint.bin"), 5)
        continued = self.make_run("continued")
        self.adapter.render_inputs({"run.steps": 10}, continued)
        self.adapter.extend_inputs(self.run, continued, {})
        self.assertFalse((continued / "input/restart.bin").is_symlink())
        with self.assertRaisesRegex(ValueError, "physics"):
            changed = self.make_run("changed")
            self.adapter.render_inputs({"run.dt": 2e-4}, changed)
            self.adapter.extend_inputs(self.run, changed, {})
        with self.assertRaisesRegex(ValueError, "cumulative"):
            limited = self.make_run("limited")
            self.adapter.render_inputs({}, limited)
            self.adapter.extend_inputs(self.run, limited, {})
        shutil.rmtree(self.run)
        moved = continued.rename(self.root / "moved run")
        execute(moved)
        full = self.make_run("full")
        self.adapter.render_inputs({"run.steps": 10}, full)
        execute(full)
        self.assertEqual((moved / "work/particles.csv").read_bytes(), (full / "work/particles.csv").read_bytes())
        self.assertEqual(self.adapter.progress(moved), {"done": 10, "total": 10, "unit": "step", "start": 5})

    @unittest.skipUnless(HAS_RUNOPS and EXECUTABLE, "set GRAIN_TEST_EXECUTABLE and install runops")
    def test_rigid_checkpoint_can_extend_a_run(self):
        config = EXPLICIT.replace("density = 3000.0\n", 'density = 3000.0\nshape_file = "shape.clump"\n')

        def prepare(name, steps):
            run = self.make_run(name, config)
            (run / "input/shape.clump").write_text("GRAINCLUMP1\n1\n1 0.4 0.4 0.4 1\n0 0 0 1\n")
            self.adapter.render_inputs({"run.steps": steps}, run)
            return run

        def execute(run):
            result = subprocess.run([EXECUTABLE, "input/grain.toml"], cwd=run, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertEqual(self.adapter.detect_status(run), "completed")

        source = prepare("rigid-source", 5)
        execute(source)
        self.assertEqual(_checkpoint_step(source / "work/checkpoint.bin"), 5)
        continued = prepare("rigid-continued", 10)
        self.adapter.extend_inputs(source, continued, {})
        shutil.rmtree(source)
        execute(continued)
        full = prepare("rigid-full", 10)
        execute(full)
        for artifact in ("work/particles.csv", "work/checkpoint.bin"):
            self.assertEqual((continued / artifact).read_bytes(), (full / artifact).read_bytes())

    @unittest.skipUnless(HAS_RUNOPS and EXECUTABLE, "set GRAIN_TEST_EXECUTABLE and install runops")
    def test_levelset_wheel_checkpoint_can_extend_a_run(self):
        from grain_dem import levelset

        shape = levelset.sphere(pitch=0.05, spacing=0.08, margin=0.25)
        config = """[run]
dt = 1e-5
steps = 10
[particles]
radius = 1.0
density = 1.0
shape_file = "sphere.levelset"
positions = [[0.0, 0.0, -4.995]]
[material]
young_modulus = 1e5
[contact]
normal = "hertz"
restitution = 0.5
friction = 0.5
[wheel]
radius = 4.0
width = 2.0
center = [0.0, 0.0, 0.0]
speed = 0.2
angular_velocity = 0.35
[output]
wheel_interval = 2
"""

        def execute(name, steps, previous=None):
            run = self.make_run(name, config)
            levelset.write(run / "input/sphere.levelset", shape)
            self.adapter.render_inputs({"run.steps": steps}, run)
            if previous:
                self.adapter.extend_inputs(previous, run, {})
            result = subprocess.run([EXECUTABLE, "input/grain.toml"], cwd=run, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertEqual(self.adapter.detect_status(run), "completed")
            summary = json.loads((run / "work/summary.json").read_text())
            self.assertEqual(summary["wheel_contacts"], 1)
            self.assertEqual(_checkpoint_step(run / "work/checkpoint.bin"), steps)
            return run

        partial = execute("ls-start", 5)
        resumed = execute("ls-resume", 10, previous=partial)
        full = execute("ls-full", 10)
        for artifact in ("particles.csv", "particles.csv.shapes.csv", "contacts.csv", "summary.json", "checkpoint.bin"):
            self.assertEqual((resumed / "work" / artifact).read_bytes(), (full / "work" / artifact).read_bytes(), artifact)
        start = (partial / "work/wheel.csv").read_bytes().splitlines()
        tail = (resumed / "work/wheel.csv").read_bytes().splitlines()[1:]
        self.assertEqual(start + tail, (full / "work/wheel.csv").read_bytes().splitlines())

    @unittest.skipUnless(HAS_RUNOPS and EXECUTABLE, "set GRAIN_TEST_EXECUTABLE and install runops")
    def test_real_template_step_limit_is_not_a_settled_packing(self):
        (self.run / "input/grain.toml").write_text(self.adapter.case_template()["grain.toml"])
        self.adapter.render_inputs({"run.steps": 10}, self.run)
        result = subprocess.run([EXECUTABLE, "input/grain.toml"], cwd=self.run, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.adapter.detect_status(self.run), "failed")
        self.assertEqual(json.loads((self.run / "work/summary.json").read_text())["status"], "max_steps")


class ContinuationKeys(unittest.TestCase):
    def test_keys_match_what_extend_inputs_lets_a_continuation_change(self):
        import fnmatch

        keys = Adapter().continuation_keys()
        for allowed in ("run.steps", "output.particles_file", "checkpoint.interval_steps"):
            self.assertTrue(any(fnmatch.fnmatchcase(allowed, k) for k in keys), allowed)
        self.assertTrue(any(fnmatch.fnmatchcase("output.wheel_interval", k) for k in keys))
        for physics in ("run.dt", "particles.count", "contact.friction", "wheel.speed", "wheel.load"):
            self.assertFalse(any(fnmatch.fnmatchcase(physics, k) for k in keys), physics)


class FileCLI(unittest.TestCase):
    def test_init_refuses_overwrite_and_direct_input_accepts_any_suffix(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "parameters"
            self.assertEqual(main(["init", str(path)]), 0)
            original = path.read_bytes()
            with self.assertRaises(SystemExit):
                main(["init", str(path)])
            self.assertEqual(path.read_bytes(), original)
            with patch("grain_dem.cli._runner", return_value="/bin/solver"), patch("grain_dem.cli.subprocess.call", return_value=7) as run:
                self.assertEqual(main([str(path)]), 7)
                run.assert_called_once_with(["/bin/solver", str(path)])

    def test_sibling_runner_works_without_venv_on_path(self):
        with tempfile.TemporaryDirectory() as directory:
            sibling = Path(directory) / "grain-sim"
            sibling.write_text("#!/bin/sh\nexit 0\n")
            sibling.chmod(0o755)
            with patch.dict(os.environ, {"PATH": "", "GRAIN_EXECUTABLE": ""}), patch("grain_dem.cli.sys.executable", str(Path(directory) / "python")):
                self.assertEqual(_runner(), str(sibling))
                with self.assertRaises(ValueError):
                    _runner("/missing/explicit-solver")


if __name__ == "__main__":
    unittest.main()
