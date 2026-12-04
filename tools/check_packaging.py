# SPDX-License-Identifier: MPL-2.0
"""Check wheel, editable and git+file installations in fresh virtual environments.

Usage: python tools/check_packaging.py build/package-dist
First run `INSTALL_PROFILE=generic python -m build --outdir build/package-dist`.
Run on a compute node at KUDPC. Git snapshots are made only in a temporary directory.
"""
import os
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]


def run(*args, **kwargs):
    subprocess.run([str(arg) for arg in args], check=True, **kwargs)


def main():
    dist = Path(sys.argv[1]).resolve()
    wheel, = dist.glob("grain_dem-*.whl")
    sdist, = dist.glob("grain_dem-*.tar.gz")
    with zipfile.ZipFile(wheel) as archive:
        metadata = archive.read(next(name for name in archive.namelist()
                                     if name.endswith(".dist-info/WHEEL"))).decode()
        assert "Root-Is-Purelib: false" in metadata, metadata
        assert "Tag: py3-none-" in metadata and "none-any" not in metadata, metadata
        binary, = [name for name in archive.namelist() if name.endswith(".data/scripts/grain-sim")]
        assert archive.getinfo(binary).external_attr >> 16 & 0o111
        catalog = json.loads(archive.read("grain_dem/data/regolith/library.json"))
        assert len(catalog) == 24
        for entry in catalog:
            for name in ("original.stl.gz", "particle_unit.obj", "particle_display.obj", "particle.clump", "occupancy.npz", "provenance.json"):
                assert f"grain_dem/data/regolith/{entry['directory']}/{name}" in archive.namelist()
        assert "grain_dem/data/regolith/LICENSE.txt" in archive.namelist()
        package_metadata = archive.read(next(name for name in archive.namelist()
                                            if name.endswith(".dist-info/METADATA"))).decode()
        assert "License-Expression: MPL-2.0 AND MIT AND Apache-2.0 AND LicenseRef-NIST-Data" in package_metadata

    with tempfile.TemporaryDirectory(prefix="grain-package-check-") as directory:
        temporary = Path(directory)
        with tarfile.open(sdist) as archive:
            archive.extractall(temporary / "source", filter="data")
        source, = (temporary / "source").iterdir()
        for name in ("build.sh", "Makefile", "setup.py", "env/laurel.env", "src/grain_kinds.f90", "src/grain_mpi.F90"):
            assert (source / name).is_file(), name
        # The sdist snapshot includes the working changes, unlike a clone of HEAD.
        run("git", "init", source)
        run("git", "-C", source, "add", ".")
        run("git", "-C", source, "-c", "user.name=Packaging Test", "-c",
            "user.email=packaging-test@example.invalid", "-c", "commit.gpgsign=false",
            "commit", "-m", "Packaging test snapshot")
        for mode, requirement in (("wheel", [wheel]), ("editable", ["-e", source]),
                                  ("git", [f"git+{source.as_uri()}"])):
            prefix = temporary / mode
            run(sys.executable, "-m", "venv", prefix)
            python = prefix / "bin/python"
            run(python, "-m", "pip", "install", "--no-cache-dir", *requirement)
            runner = prefix / "bin/grain-sim"
            assert runner.is_file() and os.access(runner, os.X_OK), runner
            run(python, ROOT / "tools/check_cli.py", runner)
            # No activation; the CLI must find its sibling solver from another cwd.
            case = temporary / f"case-{mode}"
            case.mkdir()
            shutil.copy2(ROOT / "examples/free_fall.toml", case / "grain.toml")
            run(prefix / "bin/grain", case / "grain.toml", cwd=temporary)
            assert (case / "particles.csv").is_file()
            run(prefix / "bin/pem3d", "--help", cwd=temporary)
            result = subprocess.check_output([prefix / "bin/grain", "models", "list", "--json"], cwd=temporary)
            assert len(json.loads(result)) == 24
            models = case / "models"
            run(prefix / "bin/grain", "models", "export", "all", "--output", models, cwd=temporary)
            assert (models / "flat-08/original.stl.gz").is_file()
            assert (models / "LICENSE.txt").is_file()
            mixture = case / "mixture.toml"
            mixture.write_text((ROOT / "examples/apollo-mixture.toml").read_text()
                               .replace("steps = 300000", "steps = 2"))
            run(prefix / "bin/grain", mixture, cwd=temporary)
            # The plain installation must not need trimesh to list/export data.
            run(python, "-c", "import importlib.util; assert importlib.util.find_spec('trimesh') is None", cwd=temporary)
            print(f"PASS: {mode} installation", flush=True)


if __name__ == "__main__":
    main()
