"""Bundle the native runner in wheels and editable installations."""
from pathlib import Path
import os
import shutil
import subprocess
import tempfile

from setuptools import Distribution, setup
from setuptools.command.bdist_wheel import bdist_wheel
from distutils.command.build_scripts import build_scripts

ROOT = Path(__file__).resolve().parent


class NativeDistribution(Distribution):
    def has_ext_modules(self):
        # Install into platlib, including for editable wheels.
        return True


class NativeWheel(bdist_wheel):
    def get_tag(self):
        _, _, platform = super().get_tag()
        # The executable has no CPython ABI dependency.
        return "py3", "none", platform


class NativeScripts(build_scripts):
    def get_source_files(self):
        # The executable is generated; only Fortran sources belong in the sdist.
        return []

    def run(self):
        self.mkpath(self.build_dir)
        (ROOT / "build").mkdir(exist_ok=True)
        # A fresh install prefix prevents stale binaries from entering a wheel.
        with tempfile.TemporaryDirectory(prefix="pip-native-", dir=ROOT / "build") as prefix:
            env = dict(os.environ, FPM_ACTION="install", PREFIX=prefix)
            subprocess.run(["bash", str(ROOT / "build.sh")], cwd=ROOT, env=env, check=True)
            binary = Path(prefix) / "bin" / "grain-sim"
            if not binary.is_file():
                raise RuntimeError("Native build did not install grain-sim")
            target = Path(self.build_dir) / binary.name
            shutil.copy2(binary, target)
            target.chmod(target.stat().st_mode | 0o111)
            self.outfiles = [str(target)]


setup(
    distclass=NativeDistribution,
    # Enable build_scripts/install_scripts, without packaging this placeholder.
    scripts=["grain-sim"],
    cmdclass={"build_scripts": NativeScripts, "bdist_wheel": NativeWheel},
)
