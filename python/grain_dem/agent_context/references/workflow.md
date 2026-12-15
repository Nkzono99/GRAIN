# GRAIN input/output conventions

All physics uses SI units. The solver reads exactly one TOML file. Relative output and restart paths
are based on the file's directory. Outside runops, create output subdirectories before execution.
`grain init CONFIG.toml` writes a complete 30-sphere example and refuses to overwrite an existing file.

| Setting | Meaning |
|---|---|
| `run.dt`, `run.steps` | Fixed step [s], cumulative maximum step count |
| `domain.gravity`, `lengths`, `periodic_axes` | Acceleration [m/s²], cell dimensions [m], x/y periodic axes |
| `domain.floor_offset` | Horizontal floor height in packing cases [m] |
| `particles.radius`, `density`, `count` | Radius [m], density [kg/m³], generated particle count |
| `particles.positions` | Explicit centers instead of deposition/count; optional velocities, angular_velocities, orientations |
| `particles.distribution` | fixed, uniform, normal, lognormal, loguniform, histogram |
| `particles.radius_min`, `radius_max`, `bounds_mode` | Bounded distributions: clip or truncate; fixed has no bounds |
| `particles.radius_std`, `log_sigma` | Normal standard deviation [m]; lognormal ln(r) width |
| `particles.radius_edges`, `radius_weights` | Empirical number-distribution histogram |
| `material.young_modulus`, `poisson_ratio` | Elastic modulus [Pa], Poisson ratio |
| `contact.normal`, `tangential`, `restitution`, `friction` | none/hertz/linear, mindlin/mdr, restitution, Coulomb coefficient |
| `rolling.model`, `friction`, `damping_ratio` | none/epsd/constant and rolling resistance |
| `adhesion.model`, `pull_off_force`, `work_of_adhesion` | none/constant/jkr; force [N] or work [J/m²] |
| `deposition.mode`, `seed`, `height` | rain/settle/settle_then_adhere, reproducible seed, initial clearance [m] |
| `deposition.kinetic_scope`, `kinetic_tolerance` | total/translation, chosen energy threshold [J] |
| `deposition.force_tolerance`, `overlap_tolerance` | Maximum normalized force/torque residual and overlap/radius |
| `deposition.check_interval`, `quiet_checks`, `min_steps` | Check cadence, consecutive successes and earliest stopping step |
| `deposition.pre_adhesion_kinetic_tolerance`, `pre_adhesion_force_tolerance` | Separate preparation gate in settle_then_adhere |
| `vibration.amplitude`, `frequency_hz`, `start_time` | Box translation vector [m], frequency [Hz], start [s] |
| `vibration.cycles`, `ramp_cycles` | Total cycles, quintic ramp cycles at each end; cycles ≥ 2*ramp_cycles |
| `wheel.radius`, `width`, `center` | Rigid wheel rim [m]; width 0 spans the periodic y length; axis along y, travel along +x |
| `wheel.speed`, `slip` or `angular_velocity` | Forward speed [m/s]; slip s gives omega = v/(R(1-s)), positive omega rolls forward |
| `wheel.start_time`, `ramp_time` | Rest until start (counted from placement), then a linear ramp [s] |
| `wheel.vertical`, `load`, `mass` | "fixed" height or "load": M z'' = Fz - load [N, kg]; load includes the weight |
| `wheel.grousers`, `grouser_height`, `grouser_thickness`, `initial_angle` | Plate count, height and thickness [m], angle [rad] |
| `wheel.friction`, `adhesion` | Wheel-sphere friction (default contact.friction); adhesion on/off |
| `output.wheel_file`, `wheel_interval` | Wheel time series CSV and its row interval [steps] |
| `checkpoint.file`, `interval`, `restart` | Native checkpoint path, step interval, input checkpoint |
| `checkpoint.resume` | "off" (default) or "auto": a rerun continues from an existing `checkpoint.file` |

Generation requires xy periodicity, a horizontal floor and downward gravity. Each periodic length must
exceed four maximum radii (plus JKR separation margin). Vibration is unavailable in rain mode.
`[wheel]` works with explicit positions of spheres, sphere clumps or level-set bodies. Omit deposition,
vibration and tribocharging. Prepare the bed with the same shapes used for driving. Copy positions and
orientations from particles.csv and rigid shape IDs from particles.csv.shapes.csv. Alternatively, restart
a wheel-less checkpoint of identical physics with `[wheel]` added. The wheel clock starts at that step.
Level-set grains use the measured mesh's signed-distance grid. Run them on one MPI rank with OpenMP.
Check the solver's late-contact count and largest offset relative to the grain radius. When those
affect wheel loads, compare a shorter surface-node spacing (`grain models levelset --spacing`) from
the same initial input in a separate directory. A checkpoint binds the original shape files.
To test a wider search for rim and grouser contacts alone, set `levelset_search_margin = 0.05`
in `[wheel]`. It defaults to `levelset.search_margin` (0.02). Start each variant from the same
wheel-less bed. A checkpoint with a wheel also binds the wheel's margin.
Unknown keys and inconsistent model parameters are errors, diagnosed by the Fortran reader.

The 30-sphere template uses R=35 µm, 240×240 µm, g=1.62 m/s², dt=1e-7 s,
seed 42 and a 0.3–0.4 s waiting/forcing window. Set the vertical amplitude to 3.5e-6 m
for 150 Hz, 15-cycle shaking. Both cases enable adhesion only after that window and presettling.
This is a preparation experiment, not shaking an already adhesive bed.

## Results and restart

`particles.csv`: id,x,y,z,r,vx,vy,vz,wx,wy,wz,qw,qx,qy,qz. Orientations are unit quaternions.
With `[tribocharging]` it also has charge_c,donor_sites,acceptor_sites (net charge in C).
`contacts.csv`: particle pair, floor contact (`j=0`) or wheel part (`j=-1` rim, `-1-k` grouser k),
periodic image, normal, overlap and force.
`wheel.csv`: wheel pose, velocity, spin, applied slip, force and torque on the wheel (instantaneous and
interval means), contact count, rim bottom height and travel. Drawbar pull is `fx_mean_n` (forward
positive); the driving torque is `-torque_y_mean_n_m`; sinkage = bed surface height - `rim_bottom_z_m`.
Read it with `grain_dem.read_wheel`. Snapshots do not contain the wheel.
`summary.json`: exact solver status, cumulative steps/time, particle/contact counts, energy split,
force ratio and maximum overlap ratio. Diagnostics add the box displacement, velocity and acceleration.

Snapshots hold analytic sphere state for visualization, including pose; they omit contact history.
Only the native checkpoint supports continuation. It is tied to the same build environment and
all physical/deposition settings. Only cumulative `run.steps`, output and checkpoint settings may change.
The solver checks the stored settings, checksum and state on restart. A converged checkpoint remains
converged; extending its time limit does not start a new vibration protocol.
With `resume = "auto"`, rerunning the same input in the same directory (a requeued job) continues
from its own `checkpoint.file`, ahead of `restart`; diagnostics keep the rows up to that step,
so outputs match an uninterrupted run. A missing file starts as configured; a corrupt or
mismatching one stops the run and is left in place.

For analysis from a run directory:

```bash
grain analyse work/particles.csv --config input/grain.toml --contacts work/contacts.csv --output analysis/packing
grain export-beach work/particles.csv --config input/grain.toml --contacts work/contacts.csv --template TEMPLATE.toml --output analysis/beach.toml
```

These are postprocessing options. Simulation physics and stopping parameters remain in `grain.toml`.
