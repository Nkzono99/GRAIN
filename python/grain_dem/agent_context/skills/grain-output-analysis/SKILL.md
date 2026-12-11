---
name: grain-output-analysis
description: Inspect GRAIN run outputs, distinguish geometry convergence from full rest or a step limit, compare seeded packings, and prepare BEACH geometry exports.
---

# GRAIN output analysis

Read [output and input conventions](../../references/workflow.md) before interpreting a run.

- Inspect frozen `input/grain.toml`, `work/summary.json`, diagnostics and job exit status together.
  `completed` means an explicit trajectory finished. `converged` means deposition met full-rest
  criteria; `geometry_converged` means translation met them while spin may remain.
  `max_steps` is an unfinished settling attempt even if the solver exited zero.
- Check force/torque residual, overlap, the selected kinetic-energy scope, particle count and
  late-time center changes. Separate translational and rotational energy when diagnosing nonsettling.
- Coordinates/velocities are relative to the moving floor. Box motion is in diagnostics;
  the saved quaternions rotate body vectors into this nonrotating world frame.
- Compare same-seed control and shaken cases with the same preparation/adhesion schedule.
  Confirm their pre-vibration states agree. Compare thickness, packing fraction, coordination,
  surface roughness and ID-matched displacements. Higher packing fraction alone is not crystallization.
- Report the seed count and actual conditions; do not generalize a three-seed pilot to all amplitudes.
- For wheel runs use the `*_mean_*` columns of `wheel.csv` for drawbar pull and torque; single-step
  values fluctuate with contacts entering and leaving. Measure sinkage against the undisturbed bed ahead.
- Use `grain analyse` with the frozen config and contacts. Store scripts, figures and conclusions
  in the runops analysis directory appropriate to the compared runs.
- Use `grain export-beach` with a BEACH template for a complete plasma case.
  Inspect radius shrink/overlap corrections and object-ID mapping in the adjacent `.export.json`.
  Validate the resulting case with BEACH before running its charging calculation.
- Preserve particle IDs, radii, angular velocities and quaternions. Meshes are generated for display
  or BEACH export; GRAIN evolves analytic spheres. A snapshot cannot replace a restart checkpoint.
- Before deleting trajectories, confirm the required animation/pre-vibration evidence is archived.
  Adapter keep patterns retain final state, diagnostics and checkpoint; intermediate snapshots are disposable.

Use the installed HPC workflow for substantial analysis/plotting on KUDPC and runops skills for run metadata.
