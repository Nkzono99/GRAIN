# SPDX-License-Identifier: MPL-2.0
"""Build routing contracts, without invoking a compiler or Modules."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]


class BuildProfiles(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.log = self.root / "args.json"
        fpm = self.root / "fpm"
        fpm.write_text(f"#!{sys.executable}\nimport json, os, sys\n"
                       "from pathlib import Path\n"
                       "Path(os.environ['BUILD_TEST_LOG']).write_text(json.dumps(sys.argv[1:]))\n"
                       "sys.exit(int(os.environ.get('BUILD_TEST_EXIT', '0')))\n")
        fpm.chmod(0o755)
        for compiler in ("gfortran", "ifx"):
            target = self.root / compiler
            target.write_text("#!/bin/sh\nexit 0\n")
            target.chmod(0o755)
        self.env = {key: value for key, value in os.environ.items()
                    if not key.startswith(("FPM", "GRAIN", "BUILD_TEST"))
                    and key not in {"FC", "FFLAGS", "LDFLAGS", "PROFILE", "INSTALL_PROFILE",
                                    "USE_MODULES", "MODULES_TO_LOAD", "MAKEFLAGS", "MFLAGS"}}
        self.env.update(PATH=f"{self.root}:{os.environ['PATH']}",
                        FPM=str(fpm), USE_MODULES="0", BUILD_TEST_LOG=str(self.log))

    def run_build(self, *, make=False, success=True, **env):
        command = (["make", "install", "INSTALL_PROFILE=generic", "PROFILE=debug",
                    "FPM_FC=ifx", "PREFIX=/tmp/prefix with spaces"] if make
                   else ["bash", str(ROOT / "build.sh")])
        result = subprocess.run(command, cwd=ROOT if make else self.root,
                                env=dict(self.env, **env), capture_output=True, text=True)
        if success:
            self.assertEqual(result.returncode, 0, result.stderr)
            return json.loads(self.log.read_text())
        self.assertNotEqual(result.returncode, 0)
        return result

    def test_generic_ignores_module_fc(self):
        args = self.run_build(INSTALL_PROFILE="generic", FC="nvfortran")
        self.assertEqual(args, ["build", "--compiler", "gfortran", "--profile", "release"])

    def test_active_system_beats_host_and_native_is_opt_in(self):
        for system, cpu in (("SysA", "-xCORE-AVX2"), ("SysB", "-xCORE-AVX2"),
                            ("SysCL", "-xCORE-AVX2"), ("SysC", "-xCORE-AVX2"),
                            ("SysG", "-mavx2")):
            with self.subTest(system=system):
                args = self.run_build(INSTALL_PROFILE="auto", LOADEDMODULES=f"slurm/2022:{system}/2022")
                self.assertEqual(args[2], "ifx")
                self.assertIn(cpu, args[args.index("--flag") + 1])
        args = self.run_build(INSTALL_PROFILE="native")
        self.assertIn("-march=native", args[args.index("--flag") + 1])

    def test_debug_has_no_release_optimization(self):
        for profile in ("generic", "native", "camphor", "gardenia"):
            with self.subTest(profile=profile):
                args = self.run_build(INSTALL_PROFILE=profile, FPM_ACTION="test")
                self.assertEqual(args, ["test", "--compiler",
                                       "gfortran" if profile in {"generic", "native"} else "ifx",
                                       "--profile", "debug"])

    def test_overrides_and_prefix_remain_single_arguments(self):
        args = self.run_build(INSTALL_PROFILE="camphor", FPM_ACTION="install", FPM_FC="gfortran",
                              FPM_FFLAGS="-O1 -g", FFLAGS="ignored", FPM_LDFLAGS="-L/a b",
                              PREFIX="/tmp/prefix with spaces")
        self.assertEqual(args, ["install", "--compiler", "gfortran", "--profile", "release",
                                "--flag", "-O1 -g", "--link-flag", "-L/a b",
                                "--prefix", "/tmp/prefix with spaces"])

    def test_make_exports_explicit_settings(self):
        args = self.run_build(make=True)
        self.assertEqual(args, ["install", "--compiler", "ifx", "--profile", "debug",
                                "--prefix", "/tmp/prefix with spaces"])

    def test_unknown_profile_and_build_failure_do_not_fallback(self):
        self.run_build(INSTALL_PROFILE="does-not-exist", success=False)
        self.assertFalse(self.log.exists())
        result = self.run_build(INSTALL_PROFILE="laurel", BUILD_TEST_EXIT="7", success=False)
        self.assertEqual(result.returncode, 7)


if __name__ == "__main__":
    unittest.main()
