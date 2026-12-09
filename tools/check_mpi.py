#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Verify an MPI-enabled executable with a local MPI launcher."""

import argparse
from pathlib import Path
import shlex
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    args = parser.parse_args()
    launcher = shlex.split(args.launcher)
    executable = args.executable.resolve()
    example = Path(__file__).resolve().parents[1] / "examples" / "periodic_floor.toml"
    config = example.read_text().replace('normal = "hertz"', 'normal = "hertz"\ntangential = "mdr"')
    config += '''
summary_file = "summary.json"
diagnostics_file = "diagnostics.csv"
snapshot_prefix = "snapshot-"
snapshot_interval = 500

[tribocharging]
model = "donor_acceptor"
site_length = 1e-9
patch_length = 7e-8
donor_fraction = 0.2
acceptor_fraction = 0.6
transfer_probability = 0.1

[checkpoint]
file = "state.bin"
'''

    def run(case, ranks, source, expect_error=None):
        case.mkdir()
        (case / "case.toml").write_text(source)
        result = subprocess.run([*launcher, "-n", str(ranks), str(executable), "case.toml"], cwd=case,
                                capture_output=True, text=True, timeout=60)
        if expect_error:
            assert result.returncode != 0 and expect_error in result.stderr, result.stdout + result.stderr
            assert not (case / "particles.csv").exists()
        else:
            assert result.returncode == 0, result.stdout + result.stderr
            assert result.stdout.count("Completed ") == 1, result.stdout
            if ranks > 1:
                assert result.stdout.count(f"MPI ranks: {ranks}") == 1, result.stdout

    def match(first, second, names):
        for name in names:
            assert (first / name).read_bytes() == (second / name).read_bytes(), name

    with tempfile.TemporaryDirectory(prefix="grain-mpi-test-") as temporary:
        root = Path(temporary)
        one, four = root / "one", root / "four"
        run(one, 1, config)
        # Two real particles and four ranks give both active and empty row ranges.
        run(four, 4, config)
        final_files = ("particles.csv", "contacts.csv", "summary.json", "state.bin", "snapshot-000000001000.bin")
        match(one, four, (*final_files, "snapshot-000000000500.bin", "diagnostics.csv"))
        run(root / "part", 1, config.replace("steps = 1000", "steps = 500"))
        run(root / "continued", 4, config + 'restart = "../part/state.bin"\n')
        match(one, root / "continued", final_files)

        # With four ranks and two particles, the first nonempty range is off root.
        coincident = config.replace("[265.1e-6, 100e-6, 34.99e-6]", "[34.9e-6, 100e-6, 34.99e-6]")
        run(root / "coincident", 4, coincident, expect_error="Coincident particle centers")
    print("PASS: MPI output, empty ranges, rank-changing restart and collective contact errors")


if __name__ == "__main__":
    main()
