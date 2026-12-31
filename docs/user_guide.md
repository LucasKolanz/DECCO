# DECCO user guide {#decco_user_guide}

DECCO simulates collisions and growth of particle aggregates with a
soft-sphere discrete element model. This walkthrough grows an aggregate
one monomer at a time, then collides two of the saved stages. You will
get a seven-particle trajectory and plots of momentum and energy. All
inputs come from the checkout. No external aggregate library is required.

## 1. Build the CPU executable

Use Bash on Linux with Git, GNU Make, a C++17 compiler with OpenMP
support and Python 3. On Ubuntu, `git`, `build-essential` and `python3`
cover the first run. Plotting also uses NumPy and Matplotlib.

If you already have the repository, open its root directory and skip
the clone command. For a new checkout, run these commands.

```bash
git clone --recurse-submodules https://github.com/LucasKolanz/DECCO.git
cd DECCO
```

Run the remaining examples from that directory **in the same shell**.
The first command below also initializes the JSON dependency in an
existing checkout. The CSV build uses a separate object directory and
does not require HDF5.

```bash
git submodule update --init external/json
make -C Collider -j4 HDF5_TEST=0 OBJDIR=objs/csv EXEC=objs/csv/Collider.x
```

The executable is `Collider/objs/csv/Collider.x`. The `-j4` option lets
make build up to four targets concurrently. `OMPthreads` controls threads
inside a simulation. This example uses one.

## 2. Grow a four-particle aggregate

Ballistic particle-cluster aggregation (BPCA) adds one monomer per
collision. Start with two particles and grow to four. The commands
create a new directory under your home directory and print its path.
Save that path so you can reopen the run later.

The Python block copies the checkout's defaults into a job-specific
`input.json` and sets the paths for this machine. It leaves the shared
defaults unchanged. The last line launches the simulation.

```bash
run=$(mktemp -d "$HOME/decco-demo.XXXXXXXX")
export DECCO_DEFAULT_INPUT="$PWD/default_files/default_input.json"
exe="$PWD/Collider/objs/csv/Collider.x"
printf 'Demo directory: %s\n' "$run"
python3 - "$run" <<'PY'
import json, os, sys
from pathlib import Path

root = Path(sys.argv[1]).resolve()
job = root / "growth"
job.mkdir()
settings = json.loads(Path(os.environ["DECCO_DEFAULT_INPUT"]).read_text())
settings.update(
    simType="BPCA", genBalls=2, N=4, seed=101, OMPthreads=1,
    contactModel="linearHysteretic", attractionModel="vdw", weld=False,
    v_custom="1.0", temp=-1, eta=-1, impactParameter=0,
    simTimeSeconds=0.00025, timeResolution=0.000005,
    dataSchema="v2", dataFormat="csv", outputBufferFrames=10,
    output_folder=str(job) + "/", data_directory=str(root) + "/",
    project_directory=str(Path.cwd()) + "/"
)
(job / "input.json").write_text(json.dumps(settings, indent=2) + "\n")
PY
"$exe" "$run/growth"
```

`Collider.x` takes the **directory containing input.json**. The example
keeps the input and output in the same directory because growth reads
that directory when it builds the next projectile. Without a directory
argument the executable reads the current working directory.

Expect files with prefixes `3_` and `4_`. Each addition starts a new
stage with its own clock. The requested duration is 250 microseconds
**per stage**. `timeResolution` requests one save every 5 microseconds.
The solver chooses a much smaller integration timestep.

```bash
ls "$run/growth"
head -n 3 "$run/growth/4_particles.csv"
tail -n 2 "$run/growth/4_energy.csv"
```

Look for `4_checkpoint.txt` and `timing.txt`. The final time in the
second column of `4_energy.csv` should be close to 0.00025 s. An empty
completion marker is normal. If the files are missing, check the first
error in the terminal before proceeding.

## 3. Collide two saved stages

Use the three-particle stage as the projectile and the four-particle
stage as the target. The two bodies come from the same growth history.
For independent samples, generate separate source jobs with different
seeds. Keep the source files and their original `input.json` together.

The new job imports the final geometry of each stage, clears the source
velocities and spins, and sets up a head-on impact at 5 cm/s. The
separate output directory protects the growth results. Run this block
once for each new demo directory.

```bash
python3 - "$run" <<'PY'
import json, sys
from pathlib import Path

root = Path(sys.argv[1]).resolve()
source = root / "growth"
job = root / "collision"
job.mkdir()
settings = json.loads((source / "input.json").read_text())
settings.update(
    simType="collider", N=-1, v_custom="5.0", impactParameter=0,
    simTimeSeconds=0.00008, timeResolution=0.0000016,
    projectileName=str(source / "3_trajectory.csv"),
    targetName=str(source / "4_trajectory.csv"),
    output_folder=str(job) + "/"
)
(job / "input.json").write_text(json.dumps(settings, indent=2) + "\n")
PY
"$exe" "$run/collision"
```

The target enters first, so particle IDs 0 through 3 belong to the
original target and 4 through 6 to the projectile. Both unwelded bodies
can have group ID zero. Use the original particle ordering to distinguish
them. A head-on trajectory through porous aggregates can miss individual
monomers. Check the saved geometry when contact matters.

## 4. Read the output

A **step** counts updates to the simulation. A **frame** is a saved
snapshot. A **stage** keeps the same particle count across its frames.
In `7_trajectory.csv`, seven consecutive particle rows describe one
frame. Use `step` and `time` to join that frame to the energy table.

| File in `collision/` | What it contains |
| --- | --- |
| `input.json`, `seedFile.txt` | Job settings and the seed logged at fresh startup |
| `7_particles.csv` | Radius, mass and moment of inertia by particle ID |
| `7_trajectory.csv` | Step, time, particle and group IDs, position, velocity and spin |
| `7_energy.csv` | Time series of potential, kinetic and total energy and momentum magnitudes |
| `7_restart.csv` | State needed to continue integration, including contact history and random generator state |
| `7_checkpoint.txt` | Successful stage completion marker |
| `timing.txt` | Timing report written when the job returns successfully |

This check uses Python's standard library. It verifies the final particle
IDs, matching clocks and completion marker, then prints the frame count
and final time.

```bash
python3 - "$run/collision" <<'PY'
import csv, sys
from pathlib import Path

job = Path(sys.argv[1])
def rows(name):
    with (job / name).open(newline="") as stream:
        return list(csv.DictReader(stream))

energy = rows("7_energy.csv")
trajectory = rows("7_trajectory.csv")
last = energy[-1]
frame = [row for row in trajectory if row["step"] == last["step"]]
assert sorted(int(row["particle_id"]) for row in frame) == list(range(7))
assert all(float(row["time"]) == float(last["time"]) for row in frame)
assert (job / "7_checkpoint.txt").is_file()
print(len(energy), "frames, last step", last["step"], "time", last["time"], "s")
PY
```

With the supplied defaults and seed 101, a one-thread CPU run recorded
52 frames and ended at step 2190890, about 80 microseconds. The last
regular save was at step 2190850. The v2 writer saved the remaining
40 updates as one final interval. Use the time column when comparing
runs with different timesteps. This small example checks the workflow.
For numerical acceptance criteria see @ref decco_verification_guide.

## 5. Plot the trajectories

If needed, install the plotting packages in a Python virtual environment.

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install numpy 'matplotlib>=3.7'
```

Generate both sets of figures without opening display windows.

```bash
python3 VerificationTesting/gen_growth_verification_plots.py "$run/growth" \
    --output "$run/growth.png" --save-data "$run/growth.csv" --no-show
python3 VerificationTesting/gen_collision_verification_plots.py "$run/collision" \
    --output "$run/collision.png" --save-data "$run/collision.csv" --no-show
```

Open `growth.png` to compare stages 3 and 4. Each curve starts at its
own stage time zero. In `collision.png`, look at the lower panels for
changes in the momentum vectors. The net initial momentum can be nearly
zero, so the plots use characteristic scales. A change of direction can
be visible here even if the magnitude in the energy file stays constant.

Open `collision_energy.png` to see the exchange of kinetic and potential
energy. With dissipative contact the total mechanical energy can decrease.
The companion `collision.csv` contains the plotted values and normalization
scales. In the example run, the maximum normalized linear and angular
momentum drifts were about 3.69e-14 and 1.09e-14, respectively. These
values describe one run and are sensitive to the build and inputs.

## 6. Continue an interrupted job

When a v2 run stops, first make sure no process is still writing to
the directory. Keep the complete stage together. Rerun the executable
with the original input directory. For the collision above, use

```bash
"$exe" "$run/collision"
```

If you reopened the terminal, return to the repository root, set `run`
to the printed demo directory and restore `exe` and `DECCO_DEFAULT_INPUT`
as in section 2. Do not create a new demo directory to resume.

- **Unfinished stage with a valid restart.** Integration continues from
  the update after the published step. Frames waiting in memory at
  interruption are recomputed. With `outputBufferFrames=10`, a batch
  counts ten saved frames, regardless of the number of integration steps.
- **Completed final stage.** The workflow can return immediately.
  Use a fresh directory for a new realization or a change in physics.
- **Missing or inconsistent restart.** Preserve the files and check the
  original settings and paths. Avoid editing the trajectory or creating
  a marker by hand. A snapshot can initialize a new collision but lacks
  the complete state for continuation.

Keep the original format, model, thread settings and inputs for a
reproducible continuation. For example, an interruption after the first
11 published frames of this collision leaves step 438170 committed.
The next update is 438171. See @ref decco_execution_guide for recovery
details and the separate legacy behavior.

## Configure your own job

Start each new case in its own directory. Set `simType` and
`output_folder` explicitly. The parser fills omitted settings from
`default_files/default_input.json`. An explicit zero or false overrides
a default. The annotated `default_input_verbose.json` is for reference.

| Goal | Settings to change |
| --- | --- |
| Add individual monomers | `simType="BPCA"`, initial count `genBalls`, target count `N` |
| Grow by equal clusters | `simType="BCCA"`, `symmetric=true` copies the target. A seed of two grows to four and eight, even for a target of seven. |
| Add projectiles of a selected size | `simType="BAPA"` with `M=2` for locally generated pairs. Larger fixed sizes need source aggregates. Fixed `M=1` is rejected. |
| Mix projectile sizes | Use negative `M` and a string such as `M_range="1:8"`. A draw of one follows BPCA placement. Supply external stages for draws of three or more. |
| Collide existing aggregates | `simType="collider"` with `projectileName` and `targetName` pointing to primary trajectory files |
| Relax a saved stage | `simType="relax"` and a positive `relaxIndex` matching an ordinary source stage in the job directory. Relaxation outputs use the `RELAX` prefix. |

See @ref decco_collision_guide for external projectile directories,
size sampling and impact geometry.

### Units and physical choices

DECCO uses centimeters, grams and seconds. For example, a radius of
`1e-5` cm is 0.1 micrometers. A speed of `"5.0"` means 5 cm/s.

| Setting | Meaning |
| --- | --- |
| `scaleBalls`, `density` | Radius scale in cm and material density in g/cm³ |
| `radiiDistribution`, `lnSigma` | Choose `"constant"` or `"lognormal"`. The latter uses a logarithmic width. |
| `v_custom`, `temp`, `eta` | Supply explicit speed as a string. Positive temperature in K takes precedence over that speed. Positive `eta` takes precedence over both and requires additional attraction. |
| `impactParameter` | Zero selects a central approach. Positive values specify a scaled transverse offset. Negative values request a placement search. |
| `simTimeSeconds`, `timeResolution` | Requested stage duration and output interval in seconds |
| `seed`, `OMPthreads` | Use an integer seed for repeatability and a positive integer thread count. The string `"default"` selects a time-based seed. |

Choose a single contact and attraction combination for the job.

| `contactModel` | `attractionModel` | Additional settings |
| --- | --- | --- |
| `linearHysteretic` | `vdw` | Linear hysteresis with van der Waals attraction. Welding is optional. |
| `linearHysteretic` | `none` | No additional attraction. Disable positive `eta`. Welding is optional. |
| `wada` | `none` | JKR normal contact with Wada tangential mechanics. Choose `material="quartz"` or `material="amorphousCarbon"` and `weld=false`. Adhesion is part of the contact model. |

Use `weld=true` for rigid group motion with a supported linear model.
Members retain their separations. Separate bodies can exchange momentum
during a collision. See @ref decco_contact_reference for force parameters.

### Storage and portability

`dataSchema` selects `legacy` or `v2`. `dataFormat` selects `csv` or
`h5`. The checkout defaults to legacy HDF5, so the CSV-only build above
needs an explicit CSV selection. To enable HDF5 with the development
libraries installed, check the include and library paths in
`Collider/makefile` and build separately.

```bash
make -C Collider -j4 HDF5_TEST=1 OBJDIR=objs/h5 EXEC=objs/h5/Collider.x
```

Use `Collider/objs/h5/Collider.x` for that build. Preserve the complete
job directory when transferring results. For a copied executable, set
`DECCO_DEFAULT_INPUT` to an accessible absolute template path on the new
machine. Record the repository revision, compiler flags, defaults,
seed, thread count and input aggregates with a research run.

### Troubleshooting

| Symptom | What to check |
| --- | --- |
| Missing `nlohmann/json.hpp` | Initialize `external/json` and verify `external/json/single_include/nlohmann/json.hpp` exists. |
| Missing `H5Cpp.h` | Use the CSV build or configure the HDF5 development paths. Choose a separate object directory when changing build flags. |
| Cannot open DECCO defaults | Check `DECCO_DEFAULT_INPUT` first. The executable otherwise uses the path embedded at build time. |
| Cannot open the job input | Pass the containing directory. Check JSON syntax with `python3 -m json.tool "$run/growth/input.json"`. |
| Growth keeps retrying | Inspect disconnected attempts and the chosen speed, interaction model and stage duration before changing `maxConnectedFails`. |
| A run appears to finish immediately | Check the output directory for an accepted final stage and confirm the requested particle count. |

For the full file layout see @ref decco_formats. For input inheritance
and copied binaries see @ref decco_configuration_defaults.
