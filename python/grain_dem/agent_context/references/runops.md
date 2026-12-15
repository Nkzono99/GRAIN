# GRAIN with runops 2.8+

The `grain-dem` Python package publishes entry point `grain` in `runops.adapters`.
It contains the adapter and these skills; pip also builds and installs the Fortran executable.
No runops dependency is required for standalone GRAIN; install the optional `[runops]` extra when needed.

Use `runo init grain=/absolute/path/to/GRAIN` for a source installation, or preinstall its wheel
in the project `.venv` and use `runo init grain --no-install`. The default executable name `grain`
is the Python launcher, which searches for a sibling `grain-sim` before searching PATH.
For a reproducible native executable hash, configure `local_source` or point `local_executable`
at `grain-sim`, not the Python entry-point script. Select compiler settings with `INSTALL_PROFILE`
(auto, generic, native, camphor, laurel, cinnamon, gardenia); see `env/README.md` in the repository.

Recommended simulator config (source path belongs to the user's checkout):

```toml
[simulators.grain]
adapter = "grain"
package = "/absolute/path/to/GRAIN"
resolver_mode = "local_source"
source_repo = "/absolute/path/to/GRAIN"
build_command = "make install INSTALL_PROFILE=generic PREFIX=./install"
executable = "install/bin/grain-sim"
```

Build with `runo build grain` on a compute node when on KUDPC. Inspect the generated site's module
list: runops's KUDPC default targets MPI applications, while this build uses gfortran and no MPI.
Choose modules from the actual environment. Use `runo doctor` to confirm entry-point discovery,
the native executable, and deployed skill links. Do not expect a released PyPI GRAIN package.

`runo case new NAME --simulator grain` writes the same full input as `grain init`.
Set the case job to one process, a verified partition and an appropriate walltime.
One thread and core is enough for the 30-sphere template; for large particle or contact counts raise
`threads` and `cores` together and check that the job exports the same `OMP_NUM_THREADS`
(the solver runs one thread when it is unset).
The 30-sphere pilot took 7–9 minutes per case on SysB; allow margin, then refine from actual logs.
For a quick integration check use a small explicit trajectory or a reduced step limit.
The latter is expected to report `max_steps`, not a settled packing.

The adapter applies dotted keys (including array indices) and rewrites output paths to the run's
`work/`. The frozen input uses `../work/...` because paths are TOML-relative:

- `input/grain.toml`: all final settings; command is `<native executable> input/grain.toml`.
- `work/particles.csv`, `contacts.csv`, `summary.json`, `diagnostics.csv`, `checkpoint.bin`.
- `work/wheel.csv`: only for cases with `[wheel]`; `[wheel]` counts as physics for continuations.
- `work/snapshots/snapshot-*.bin`: enabled only when snapshot settings are present.
- `input/restart.bin`, `restart_source.json`: copied restart plus original path, step and SHA256.

Output filenames are managed by the adapter; customize cadence and physical settings in TOML.
Missing/malformed summary, missing final particles, or `max_steps` are adapter failures.
`converged`/`geometry_converged` require the matching stopping scope; explicit `completed`
requires the requested step count. Use `runo sync` and `runo status` for run state and
`work/summary.json` for the solver's stop reason.
Progress is cumulative steps toward the upper limit; settling can terminate early, so its ETA
is an upper-limit estimate, not a prediction of convergence time.

`runo new --from RUN --continue --set run.steps=NEW_TOTAL` copies the checkpoint into the new run.
It remains restartable if the original run moves or its work directory is purged.
The adapter rejects physics/seed/dt changes and a limit not exceeding the checkpoint step.
Checkpoint integrity and exact compatibility are ultimately checked by the solver.
For requeued or resubmitted jobs, set `checkpoint.resume = "auto"` in the case TOML: the adapter always sets
`checkpoint.file = "../work/checkpoint.bin"` and the job prelude keeps `work/`, so a rerun continues from it.
