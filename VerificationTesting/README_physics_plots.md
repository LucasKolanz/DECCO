# Collision and growth physics plots

`gen_collision_verification_plots.py` plots one collision case.
`gen_growth_verification_plots.py` overlays **all saved stages** in one growth
case on common axes, with a distinct color, line style, and marker per curve.
BPCA and BCCA get separate figures. The scripts read the CSV output produced by
the new verification generators; they do not require the broader `utils.py`
dependencies. Install NumPy and Matplotlib (3.7 or newer) in your Python environment.

Each script writes two figures:

1. **Momentum:** normalized total linear and angular momentum magnitudes in the
   top panels, with normalized vector drift from the initial snapshot below.
2. **Energy:** kinetic, potential, and total mechanical energy versus time,
   in erg. All growth stages appear on each energy panel too.

Vector drift is useful because a constant momentum magnitude can hide a change
in direction. Energy evolution helps identify unexpected jumps, unstable motion,
and collision dissipation. Total mechanical energy is not generally constant
for DECCO's dissipative collisions; these plots do not assume otherwise.

## Run

Use the same attempt ID as `run_tests.sh` (currently 1), and replace the data root:

```bash
python3 VerificationTesting/gen_collision_verification_plots.py \
  /your/data/testJobs/collisionVerification_1/head_on \
  --output head_on.png --save-data head_on.csv --no-show

python3 VerificationTesting/gen_growth_verification_plots.py \
  /your/data/testJobs/growthVerification_1/BPCA \
  --output BPCA.png --save-data BPCA.csv --no-show
```

These write `head_on.png`, `head_on_energy.png`, `BPCA.png`, and
`BPCA_energy.png`. Use `--energy-output` to choose the energy filename separately.
Omit `--no-show` to display figures as well as saving them. `plot_tests.sh` now
includes both collision cases and both growth modes, saves their new plots
without opening windows, and retains its existing welding invocation. Output
files are written to the current working directory and replaced if rerun.
Run from an output directory if you want to keep different attempts separate.

For large growth runs, select a readable subset with `--stages 3 5 8`.
Without that option, every numeric `<index>_simData.csv` stage is included.
The collision plotter chooses the largest index by default; `--data-index`
selects another. Stage index and actual particle count are both shown in legends.

## Definitions and interpretation

For each saved snapshot the scripts recompute **vectors** from particle data:

```text
P(t) = sum_i m_i v_i(t)
L(t) = sum_i [r_i(t) cross (m_i v_i(t)) + I_i omega_i(t)]
```

The scalar `p` and `L` columns in the energy file cannot measure changes in
direction and are not used as the momentum diagnostics. Angular momentum
includes orbital and intrinsic monomer spin terms, using the saved positions
about their fixed coordinate origin. Snapshots are not recentered. These
plotters are for the nonperiodic collision/growth cases; wrapped periodic
positions need a separate treatment.

Each stage has its own fixed initial scales:

```text
P_star = sum_i m_i |v_i(0)|
R_star = max_i [|r_i(0) - COM(0)| + radius_i]
L_star = R_star P_star + sum_i I_i |omega_i(0)|
```

The plotted quantities are `|P(t)| / P_star`, `|L(t)| / L_star`,
`|P(t)-P(0)| / P_star`, and `|L(t)-L(0)| / L_star`.
They are dimensionless characteristic-scale diagnostics, **not** ratios to net
initial momentum. In a center-of-mass frame the initial net linear momentum
may vanish, and a head-on collision may have zero initial angular momentum.
This normalization remains defined for such moving collisions. It need not
start at one. The angular scale deliberately differs from the welding plot's
`sum_i |L_i(0)|`, which can vanish in a head-on configuration.

For an initially stationary case, supply explicit positive `--p-scale` and
`--l-scale` in CGS units; the scripts do not silently insert an arbitrary epsilon.
Overrides apply to every selected stage. The CSV export records both scales,
raw momentum vector components, normalized magnitudes/drifts, energies, stage
index, particle count, saved time, and time since the stage's first selected row.

Collision x-axes show saved simulation time. Growth x-axes show time since each
stage's first selected snapshot, so stages of different durations share the
same physical-time axis without stretching their trajectories. The baseline
resets per stage because adding a projectile changes the system. Do not treat
momentum differences between successive stages as conservation errors.

`--first-line` and `--steps` optionally restrict snapshots. Normalization and
drift then refer to the **first selected snapshot**, as in the welding plotter.
The reader rejects missing files, malformed/nonfinite data, non-increasing
timestamps, and unequal particle/energy row counts instead of silently trimming
outputs. Wait until the simulation finishes before plotting.

These are diagnostics, not automatic pass/fail tests. Inspect the time extent
against the requested duration, and choose tolerances from trusted runs and
timestep convergence studies. Do not infer conservation just from a flat
magnitude curve; use the vector-drift panels too.

## Tests

```bash
python3 -m unittest discover -s VerificationTesting -p test_verification_physics_plots.py -v
bash -n VerificationTesting/plot_tests.sh
```

Analytic fixtures cover zero-net head-on momenta, orbital plus spin angular
momentum, a direction change with constant momentum magnitude, explicit scales,
snapshot selection, invalid output rejection, stage ordering, and both headless
plot/CSV export paths.

The six tests passed, and the scripts also generated figures and CSV exports
from fresh CPU simulations: BPCA and BCCA growth to N=4, followed by head-on
and off-axis collisions between those generated four-particle aggregates.
The plot layouts were inspected. These checks validate the analysis workflow;
they do not establish universal conservation-error tolerances for DECCO.

## Recording cadence comparisons

`plot_tests.sh` now calls `gen_recording_verification_plots.py` for both
`particles` and `welded` pairs in `recordingVerification_<attempt>`.
Each figure shows maximum per-particle position, velocity and spin differences,
normalized total linear/angular momentum vector differences, and absolute total
energy differences. Momentum scales are the sparse run's fixed initial scales.

Dense samples are linearly interpolated onto sparse physical times within their
common saved range; there is no extrapolation. Markers represent every compared
sparse snapshot. Differences include interpolation error, especially during
rapid contact dynamics, so these plots are not an automatic pass/fail test.
The CSV includes the nearest dense time gap. The script prints both saved ranges
and comparison coverage; check logs separately for early termination. Particle
ordering must be consistent between runs. The script checks matching constants
and initial states. It loads both particle trajectories into memory, appropriate
for these small verification jobs.

For headless use, invoke the script with `--no-show`. Alignment unit tests are
included in the existing Python discovery runner. Tests and simulations were not
run during preparation; Python and shell syntax were checked.
