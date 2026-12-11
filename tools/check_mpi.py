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
interval = 250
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

        # Checkpoint while the initial MDR contacts and their springs still exist.
        early = config.replace("steps = 1000", "steps = 3")
        run(root / "early-serial", 1, early)
        run(root / "early-mpi", 4, early)
        match(root / "early-serial", root / "early-mpi", ("contacts.csv", "state.bin"))
        assert len((root / "early-serial/contacts.csv").read_text().splitlines()) > 1
        run(root / "serial-continuation", 1, config + 'restart = "../early-mpi/state.bin"\n')
        match(one, root / "serial-continuation", final_files)

        # New particle rows arrive while older contacts still own spring history.
        rain = example.with_name("tribocharging.toml").read_text()
        for before, after in (("steps = 400000", "steps = 150"), ("count = 60", "count = 12"),
                              ("interval = 4e-4", "interval = 9e-7"), ("height = 1e-4", "height = 2e-8"),
                              ("speed = 0.05", "speed = 0.1\ncheck_interval = 1\nmin_steps = 150"),
                              ("snapshot_interval = 20000", "snapshot_interval = 25"),
                              ('normal = "hertz"', 'normal = "hertz"\ntangential = "mdr"')):
            rain = rain.replace(before, after)
        rain += '\n[checkpoint]\nfile = "state.bin"\ninterval = 11\n'
        run(root / "rain-one", 1, rain)
        run(root / "rain-four", 4, rain)
        match(root / "rain-one", root / "rain-four", ("particles.csv", "contacts.csv", "diagnostics.csv",
                                                     "summary.json", "state.bin", "snapshot-000000000150.bin"))
        assert len((root / "rain-four/particles.csv").read_text().splitlines()) == 13

        # A dense bed followed by sparse rows exercises weighted range boundaries.
        def grid(spacing, height, layers):
            return [f"[{(x+.5)*spacing}, {(y+.5)*spacing}, {height+(z+.5)*spacing}]"
                    for z in range(layers) for y in range(8) for x in range(8)]

        positions = ",\n".join(grid(1.999e-4, 0.0, 8) + grid(3.998e-4, 2.5e-3, 4))
        skewed = f"""
[run]
dt = 1e-8
steps = 4
[particles]
radius = 1e-4
density = 3000.0
positions = [
{positions}
]
[material]
young_modulus = 1e8
[contact]
normal = "hertz"
restitution = 0.5
friction = 0.5
[output]
particles_file = "particles.csv"
contacts_file = "contacts.csv"
summary_file = "summary.json"
[checkpoint]
file = "state.bin"
interval = 2
"""
        run(root / "skewed-one", 1, skewed)
        run(root / "skewed-four", 4, skewed)
        match(root / "skewed-one", root / "skewed-four", ("particles.csv", "contacts.csv", "summary.json", "state.bin"))

        # A wheel on a lattice bed: its state, CSV and contacts agree for any rank count,
        # with the replicated (Mindlin) and the distributed (MDR) contact evaluation.
        wheel = example.with_name("wheel.toml").read_text()
        for before, after in (("steps = 20000", "steps = 4000"), ("start_time = 2e-3", "start_time = 1e-3"),
                              ("ramp_time = 2e-3", "ramp_time = 1e-3"), ("wheel_interval = 200", "wheel_interval = 100")):
            wheel = wheel.replace(before, after)
        wheel += '\n[checkpoint]\nfile = "state.bin"\ninterval = 1000\n'
        finite = wheel.replace('periodic_axes = ["x", "y"]', 'periodic_axes = ["x"]').replace(
            "grousers = 8", "width = 4e-4\ngrousers = 8")
        for name, source in (("wheel", wheel),
                             ("wheel-mdr", wheel.replace('normal = "hertz"', 'normal = "hertz"\ntangential = "mdr"')),
                             ("wheel-finite", finite)):
            files = ("particles.csv", "contacts.csv", "summary.json", "wheel.csv", "state.bin")
            for ranks in (1, 2, 4):
                run(root / f"{name}-{ranks}", ranks, source)
            match(root / f"{name}-1", root / f"{name}-2", files)
            match(root / f"{name}-1", root / f"{name}-4", files)
            assert any(int(line.split(",")[1]) < 0 for line in (root / f"{name}-1/contacts.csv").read_text().splitlines()[1:])
            run(root / f"{name}-part", 2, source.replace("steps = 4000", "steps = 2500"))
            run(root / f"{name}-continued", 4, source + f'restart = "../{name}-part/state.bin"\n')
            match(root / f"{name}-1", root / f"{name}-continued", files[:3] + files[4:])
            rows = (root / f"{name}-1/wheel.csv").read_text().splitlines(keepends=True)
            assert (root / f"{name}-continued/wheel.csv").read_text() == rows[0] + "".join(rows[27:])

        # Rigid clumps, with or without a wheel, run on one rank.
        shape = root / "sphere.clump"
        shape.write_text("GRAINCLUMP1\n1\n4.1887902047863905 1.6755160819145563 1.6755160819145563 "
                         "1.6755160819145563 1\n0 0 0 1\n")
        clumps = example.with_name("wheel.toml").read_text().replace(
            "density = 3000", f'density = 3000\nshape_file = "{shape}"').replace("[rolling]\nfriction = 0.1\n", "")
        run(root / "wheel-clumps", 2, clumps, expect_error="MPI runs currently require spherical particles")

        # With four ranks and two particles, the first nonempty range is off root.
        coincident = config.replace("[265.1e-6, 100e-6, 34.99e-6]", "[34.9e-6, 100e-6, 34.99e-6]")
        run(root / "coincident", 4, coincident, expect_error="Coincident particle centers")
    print("PASS: MPI output, weighted and empty ranges, MDR checkpoints, rank-changing restart, rain, wheel and collective errors")


if __name__ == "__main__":
    main()
