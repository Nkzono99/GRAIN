---
name: grain-case-design
description: Create or review GRAIN DEM parameter files (grain.toml) and runops cases for sphere deposition, radius distributions, vibration comparisons, job resources and checkpoint continuation. Use when asked to set up, change or extend a GRAIN run, for example 「GRAIN のケースを作って」「振動あり・なしを比べたい」「堆積の計算を続きから延長して」.
---

# GRAIN case design

Run the simulator as `grain-sim input/grain.toml`, or `grain path/to/grain.toml`.
Keep physical and stopping settings in TOML; runops overrides must appear in its frozen input.
Read [workflow and inputs](../../references/workflow.md) for paths, units and restart restrictions.

- Start from `grain init path/to/grain.toml` or `runo case new NAME --simulator grain`.
  The shared template is 30 fixed-radius spheres under lunar gravity, with a zero-amplitude waiting window.
  It is an approximately 3-layer packing example, not a universal material calibration.
- Translate intent into radius/count, periodic area, gravity, contact/rolling/adhesion,
  deposition, vibration and stopping criteria. Keep unspecified physical choices explicit in the case.
- For a matched vibration comparison, vary only `vibration.amplitude` within each seed;
  use identical start, duration, ramp and adhesion procedure in the zero-amplitude control.
- `deposition.kinetic_scope = "translation"` accepts static sphere geometry with possible free spin.
  Use it when requested for geometry preparation; use `"total"` for full mechanical rest.
  Always preserve angular velocities and orientations.
- Preserve dt convergence and contact-overlap checks. A completed scheduler job is not proof of settling.
- Use one process per GRAIN run. Use several OpenMP threads and matching CPU cores for large particle or contact counts. Run independent seeds as separate jobs.
  For KUDPC, use the installed HPC workflow and verified partition; build and run on compute nodes.
- For runops setup and local Fortran builds, use the [runops reference](../../references/runops.md).
- Continue a run using a copied checkpoint, unchanged physics/seed/dt, and a larger cumulative
  `run.steps`. A new forcing history or different seed requires a new simulation.
- For long jobs that may be requeued, set `checkpoint.interval` and `checkpoint.resume = "auto"`.
- For a rover wheel, prepare the bed in a separate run, then add `[wheel]` with explicit positions
  or a wheel-less checkpoint. Start the wheel clear of the bed (vertical = "load" lowers it) and
  make the x period longer than the track that must stay undisturbed.

Leave a complete parameter file and record purpose, units, seed, stopping scope and resource estimate.
Use runops's own skills for submission, status and housekeeping within the user's authorization.
