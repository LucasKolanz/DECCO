# Additional simulation verification jobs

These generators follow `make_weld_verification.py`: build/copy `Collider.x`,
write each job's `input.json`, and optionally run locally or submit to Slurm.
They use only the Python standard library. Existing welding and big-box
generators are unchanged.

| Generator | Default cases | Purpose |
| --- | --- | --- |
| `make_collision_verification.py` | Head-on and off-axis non-welded collisions | Exercise loading, collision setup, particle forces, and integration |
| `make_growth_verification.py` | BPCA and symmetric BCCA to 8 particles | Exercise projectile creation, copying/merging, and repeated output initialization |
| `make_recording_verification.py` | Sparse/dense output for non-welded and welded collisions | Check whether recording frequency changes the simulated trajectory |

All cases use a fixed seed (101 by default), CSV output, one thread, and the
non-JKR force model used by the existing welding generator. They inherit
material/force constants from `default_files/default_input.json`. For comparisons
across code versions, keep that file, executable build settings, and source
aggregate files unchanged. Archive the baseline job folders before refactoring.

## Prepare or run

From the repository root:

```bash
# Prepare only; builds but does not launch simulations.
python3 VerificationTesting/make_collision_verification.py --attempt-id 2
python3 VerificationTesting/make_growth_verification.py --attempt-id 2
python3 VerificationTesting/make_recording_verification.py --attempt-id 2

# Launch the prepared jobs locally (one at a time).
python3 VerificationTesting/make_collision_verification.py --attempt-id 2 --run
python3 VerificationTesting/make_growth_verification.py --attempt-id 2 --run
python3 VerificationTesting/make_recording_verification.py --attempt-id 2 --run
```

Jobs go under `<data_directory>/testJobs/<suite>_<attempt>/<case>/`.
`--data-dir /your/data` overrides the root from the default input file.
`--executable /path/to/Collider.x` uses an existing build instead of calling make.
`--help` lists the common timing, seed, thread, and speed settings.
For growth, `--tot-time` is the duration of **each addition**, not the whole job.
`--mode BPCA` or `--mode BCCA` selects one growth mode.

`run_tests.sh` now runs welding plus these three generators. Its existing
big-box invocation remains commented out, as it was before this change.
The commands in that file include `-r`: **running the shell script launches
simulations**. Edit its attempt IDs/paths/compute options as needed; remove `-r`
from each active command to prepare only. The shell script stops on command
failure; the unchanged welding generator still has its original subprocess
error-handling behavior.

## Inputs you may need to fill in

Collision and recording jobs default to the same aggregate locations as the
welding test:

```text
<data_directory>/testData/lognorm_0/N_300/T_1000/15_simData.csv
<data_directory>/testData/lognorm_1/N_300/T_1000/15_simData.csv
```

Change `--N-collide`, or pass `--projectile /path/15_simData.csv` and
`--target /path/15_simData.csv`. Each input needs its matching `*_constants.csv`
and the original `input.json` alongside it. Keep the source aggregates fixed
between comparison runs. The generator warns about missing inputs when
preparing, and refuses to launch until they exist. BPCA and symmetric BCCA
generate their own initial particles and need no aggregate files.

Existing completed/submitted jobs are skipped. Changed configurations and
partial runs are refused, preserving their outputs; use a fresh `--attempt-id`.
To resubmit a failed Slurm job, also use a new attempt ID. Launch failures return
a nonzero status; local stdout/stderr are saved as `sim_output.txt` and
`sim_errors.txt` in each job directory.

For Slurm:

```bash
python3 VerificationTesting/make_growth_verification.py --attempt-id 3 \
  --run --compute slurm --partition YOUR_PARTITION \
  --account YOUR_ACCOUNT --slurm-setup /path/to/modules.sh
```

The optional setup file contains your site's module loads/environment setup.
Build in the appropriate environment first. The generated batch script uses
one Slurm task with OpenMP threads. Submission is not a verification pass;
inspect the resulting output after the job finishes.

## Analysis still to fill in

Every job contains `verification.json` with a `checks_to_implement` checklist.
These are simulation generators, not automatic physics validators. The local
runner checks the exit code and presence of output/timing files only.

- **Collisions:** verify finite data, mass/particle count, momentum drift,
  contact occurrence, energy loss, and final geometry against a trusted baseline.
  Use an absolute physical scale when initial momentum is near zero. Dissipation
  means constant total mechanical energy is not an appropriate general test.
- **Growth:** verify final particle count, expected size progression, mass,
  connectedness, and reproducibility of each stage. Tune the seed, speed, and
  per-collision duration if the chosen particles do not stick.
- **Recording:** compare sparse and dense runs *within* each physics mode.
  Match physical timestamps from energy output rather than row numbers. Rounding
  the output interval to integration steps can produce different last saved
  times. Check simulated duration before comparing states, then choose tolerances
  for position, velocity, spin, momentum, and welded pair distances.

Adaptive stepping is not included: in the current source the calls guarded by
`dynamicTime` in the integration loops are commented out. A fixed/adaptive test
needs that behavior restored/defined first. A mid-step restart comparison is
also deferred: the CSV loader explicitly does not support mid-simulation
restart. That test should use an HDF5 build and a deliberately controlled
checkpoint, with restart timing and random-state expectations defined.

Check the job-generator plumbing without running simulations:

```bash
python3 -m unittest discover -s VerificationTesting -p test_verification_jobs.py -v
bash -n VerificationTesting/run_tests.sh
```

## Validation performed for this addition

The six Python launcher tests and shell syntax check passed. Using the CPU build
at repository commit `184a287`, both default growth modes completed at N=8.
The two collision cases and four recording cases also completed locally using
the generated four-particle BPCA/BCCA aggregates as projectile/target inputs.
Particle output was checked for finite values in all eight cases; collision and
recording energy output was checked too. These were execution smoke tests,
not a validation of physical tolerances or the user's external 15-particle
fixtures. Actual Slurm submission was not tested; the submission test uses a
stub command.

In that recording smoke test, sparse and dense cases saved 11 and 51 rows,
respectively, but only their initial timestamps matched exactly. The final
saved times differed slightly because of timestep rounding. A trajectory
comparison needs a defined interpolation/alignment policy before it can be
used as an automated pass/fail test.

## Quick JKR regression

Use a fresh v2 attempt for the quick baseline. These examples reserve 230 for
the baseline and 231 for a later comparison. Keep 220 for full JKR runs.

```bash
bash VerificationTesting/run_tests.sh -j 4 --attempt-id 230 --data-schema v2 --quick-jkr
bash VerificationTesting/run_tests.sh -j 4 --attempt-id 231 --data-schema v2 --quick-jkr --compare-to 230
```

Choose one of `--quick-jkr`, `--include-jkr` (full), or `--skip-jkr`. Only the
two unwelded material cases change. Quick mode uses five particles per body
and 20 microseconds, full mode uses fifteen and 80 microseconds. Both use the
same speed, impact parameter, timestep rule and 50 requested output intervals.
The quick suite needs `5_simData.csv`, `5_constants.csv` and `input.json` in
both input directories listed above, in addition to the regular suite inputs.
Use `--prepare-only` without `--compare-to` to check inputs before launching.

The runner checks both quick cases, including completed jobs skipped on rerun.
The first frame must start separated or just touching. At least one later
saved frame must show a strictly positive overlap between an original target
particle and an original projectile particle, with another frame afterward.
A saved overlap is evidence of contact, not a measurement of its exact onset.
A brief collision entirely between saves can fail this check. Inspect the
reported minimum surface gap and trajectory before accepting a new baseline.
For full-duration evolution use `--include-jkr`.

## Interaction backend checks

Run the short integration checks from the repository root.

```bash
python3 VerificationTesting/verify_interactions.py -j 4
```

Here `-j` controls compilation. The driver builds a serial reference without
OpenMP and compares it with OpenMP builds using 1, 2 and 4 threads. Each
configuration runs six cases with six spheres for eight steps.

| Contact and attraction | Configuration |
|---|---|
| Linear with vdW | Free particles and three welded pairs |
| Linear without attraction | Free particles and three welded pairs |
| Wada without additional attraction | Quartz and amorphous carbon particles |

The linear pair loop uses OpenMP. The Wada loop remains serial within each
rank. Every CPU case also checks pair ownership and summed accelerations,
angular accelerations and energy for 2, 3 and 17 emulated ranks. The last
case has more ranks than pairs. These local checks exercise no MPI collectives.

### Testing additional backends

Run the following commands separately on machines with the relevant tools.
Each requested backend must build and run successfully for the command to pass.

```bash
python3 VerificationTesting/verify_interactions.py --mpi
python3 VerificationTesting/verify_interactions.py --gpu
```

- MPI uses `mpic++` and `mpirun`. Set `MPICXX` and `MPIEXEC` to override
  them. For example, use `MPIEXEC=srun` within a suitable allocation.
  Provide at least three ranks and two cores per rank. The driver runs
  2 and 3 ranks with one thread each and 2 ranks with two threads each.
  It also checks that final particle states agree across ranks. The probe
  initializes MPI and calls the stage runner directly. The MPI startup guard
  in `Collider.x` remains in place.
- GPU uses NVIDIA HPC SDK `nvc++` (override with `NVCXX`) and requires an
  NVIDIA device. A device check rejects host fallback. This covers only
  unwelded linear particles with vdW and legacy output.

The probe checks all 16 combinations of contact, attraction, welding and
CPU/GPU capability flags. It compares four recorded frames of time, potential,
kinetic and total energy and momentum magnitudes, plus final positions,
velocities and spins. Each field uses a relative tolerance and an absolute
tolerance scaled by that column's largest serial magnitude. The factor is
1e-11 on CPU and 1e-8 on GPU. These are cross-backend consistency checks.
Use the full physics regressions for longer trajectories.

The driver uses temporary job directories and separate CSV-only builds under
`Collider/objs/check-*`. Remove the corresponding build directory after
changing compilers. The driver leaves `Collider.x` and existing attempts alone.

## Full interaction regression (35.81)

Run from the repository root. First inspect the available attempts.

```bash
python3 VerificationTesting/full_regression.py --list
```

Choose trusted post-restitution, pre-refactor attempts. The inventory checks
completeness and format. It cannot establish which binary produced an old
attempt. Supply the two IDs only when the provenance is known.

```bash
python3 VerificationTesting/full_regression.py -j all \
    --legacy-baseline LEGACY_ID --v2-baseline V2_ID
```

If either reference is missing or uncertain, generate both with the corrected
restitution implementation at commit `a80e68c`.

```bash
python3 VerificationTesting/full_regression.py -j all --fresh-baselines
```

This second route runs 40 jobs in four suites, including two full runs per
JKR material. The script exports the pinned commit from local Git history,
copies the checkout's nlohmann JSON headers, and compiles in a temporary
directory. The old job generators use the old defaults. The temporary source
and build disappear on exit. Generated jobs remain in the data directory.
The current checkout builds separately under `Collider/objs/full-regression`
with CSV output and HDF5 disabled. Use `--executable PATH` for a prebuilt
candidate. Use `--data-dir PATH` to point to the directory containing
`testData` and `testJobs`.

Each candidate uses a fresh ID printed before launch. The default is one
above the highest existing ID, then the next ID. Override with `--legacy-id`
and `--v2-id`. Run one driver per data directory at a time. The job limit
applies within each suite. Each simulation uses one thread.

| Comparison | Stages | Coverage |
|---|---:|---|
| Legacy reference vs current legacy | 15 | Seven 15+15 collision and recording runs, six BPCA and two BCCA stages |
| v2 reference vs current v2 | 17 | Same cases plus 15+15 quartz and amorphous carbon JKR runs for 80 microseconds |
| Current legacy vs current v2 | 15 | Shared stages and frames, allowing one additional final v2 frame |

The driver checks inputs, timings, checkpoint markers, stage sets, frame counts,
finite values, expected end times within 0.1%, and v2 restart boundaries.
The existing comparator checks matching inputs and field deltas, including
random engine state for v2 pairs. New dry contact has no pre-refactor
counterpart and stays in the separate interaction backend checks.
Each comparison writes `errors.csv` and `failures.txt` under
`testJobs/comparison_LEFT_RIGHT`. Plots are generated for the two same-schema
comparisons unless `--no-plots` is selected. Review the plots for physical
behavior. Matching a reference can reproduce an existing physics issue.

To repeat comparisons only, pass all four IDs.

```bash
python3 VerificationTesting/full_regression.py --compare-only \
    --legacy-baseline LEGACY_ID --v2-baseline V2_ID \
    --legacy-id NEW_LEGACY_ID --v2-id NEW_V2_ID
```
