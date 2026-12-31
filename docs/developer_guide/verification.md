# Choosing and interpreting verification tests {#decco_verification_guide}

For a first growth run and a collision using its saved stages, see @ref decco_user_guide.

Start with the behavior that could have changed. A recording change can
leave positions untouched while breaking restart. A contact change can
match the serial implementation on every backend and still disagree with
the physics baseline. Each test below answers a different question.

## Choose coverage

| Change | First check | Broader evidence |
| --- | --- | --- |
| Documentation or comments | Check the diff and build Doxygen | Exercise any new command examples |
| Generator, comparison or plotting script | Python suite | Prepare jobs and compare archived attempts |
| Output, buffering or restart | Data suite and `check-step-recording` | Compare uninterrupted and resumed trajectories, then compare recording cadences |
| Initialization, growth or integration | Collider suite | Check stage progression, conservation and matching reference trajectories |
| Force law, pair traversal or parallel reduction | Contact tests and interaction probe | Run affected collision cases and the full regression before accepting a physics refactor |
| Intentional physics change | Independent analytic or limiting case | Explain differences from the old reference before adopting a new one |

Run examples from the repository root. The local verification driver
uses Linux CPU affinity and `taskset`. Use a Python environment with
NumPy and Matplotlib. HDF5 checks also need the HDF5 development
libraries for C++ and `h5py` for Python.

@dot
digraph verification {
 graph [bgcolor="transparent", nodesep=0.24, ranksep=0.30];
 node [shape=box, style="rounded,filled", fillcolor="#edf5fb", color="#416785", fontname="Helvetica", fontsize=11];
 edge [color="#415975", fontname="Helvetica", fontsize=10, arrowsize=0.65];
 inputs [label="Fixed inputs and recorded build"];
 prep [label="Prepare attempt directories"];
 run [label="Launch queued jobs"];
 records [label="Inspect logs, stages and end times"];
 compare [label="Compare against a trusted attempt"];
 plots [label="Review physical diagnostics"];
 report [label="Investigate the first divergence"];
 inputs -> prep -> run -> records;
 records -> compare;
 records -> plots;
 compare -> report [label=" mismatch"];
 plots -> report [label=" unexpected behavior"];
}
@enddot

## Fast checks without external aggregates

```bash
bash VerificationTesting/unit_tests.sh
bash VerificationTesting/unit_tests.sh collider
bash VerificationTesting/unit_tests.sh data
bash VerificationTesting/unit_tests.sh utilities
bash VerificationTesting/unit_tests.sh python
```

The first command runs all suites. Choose one of the remaining commands
to narrow the run. The shell driver invokes make with twelve build jobs
and discovers Python files matching `test_*.py`. Check the skipped count
as well as the exit status. For a CSV-only build, use a separate object
directory so an earlier HDF5 build cannot supply stale objects.

```bash
MAKEFLAGS='HDF5_TEST=0 OBJDIR=objs/check-csv' bash VerificationTesting/unit_tests.sh data
make -C Collider check-contact-forces check-initial-forces check-potential-energy
make -C Collider check-rigid-body check-rigid-dynamics check-cpu-step
make -C Collider check-restart check-stage-io check-step-recording
```

The standalone make examples use the checkout's default build settings.
`check-restart` covers serialization, compatibility and contact history.
`check-stage-io` exercises actual continuation, including interruption
with uncommitted frames. See @ref decco_execution_guide for the worked
step-26 example.

### Does the parallel implementation agree with serial?

```bash
python3 VerificationTesting/verify_interactions.py -j 4
python3 VerificationTesting/verify_interactions.py -j 4 --mpi
python3 VerificationTesting/verify_interactions.py -j 4 --gpu
```

Here `-j` controls compilation. The default compares OpenMP runs at one,
two and four threads against serial results for linear and welded linear
contact with and without vdW, plus quartz and amorphous carbon Wada
contact. Emulated pair partitions also run without MPI.

The optional MPI probe runs two and three ranks and a two-rank,
two-thread hybrid case. It uses `MPICXX` and `MPIEXEC` when supplied.
The production MPI launch guard is independent of this probe. The GPU
probe requires NVIDIA OpenACC support and covers unwelded linear contact
with vdW only. See @ref decco_interaction_guide for the execution paths.

## Prepare a reproducible attempt

An **attempt** groups job directories under a shared numeric ID. A
**job** runs one simulation. A **stage** is one particle count within
that job. Growth accounts for the difference between job and stage totals.

| Suite | Jobs | Stages | Cases |
| --- | ---: | ---: | --- |
| Welding | 1 | 1 | Rigid 15+15 collision |
| Collision | 2 | 2 | Head-on and off-axis |
| Growth | 2 | 8 | BPCA at 3 through 8 particles and BCCA at 4 and 8 |
| Recording | 4 | 4 | Sparse and dense saves for particle and welded motion |
| Optional v2 JKR | 2 | 2 | Unwelded quartz and amorphous carbon |

**Both schemas queue nine jobs by default.** The v2 flags `--quick-jkr`
and `--include-jkr` each bring the total to eleven. Choose one. Quick
uses 5+5 particles for 20 microseconds. Full uses 15+15 for 80 microseconds.
The quick check requires a saved cross-aggregate overlap after initialization
and before the final frame. A brief contact can fall between saves.
Keep separate IDs for quick and full runs. See @ref decco_jkr_verification.

Use `--data-dir` to specify the parent of `testData` and `testJobs`.
Without it, the scripts use the configured data directory. For the ordinary
collision inputs, each of `testData/lognorm_0/N_300/T_1000/` and
`testData/lognorm_1/N_300/T_1000/` needs `15_simData.csv`,
`15_constants.csv` and the corresponding `input.json`. Quick JKR also
needs the five-particle fixtures. Keep the source files identical when
moving between machines.

The following example uses attempt 4201. Choose an unused ID. The first
command builds or copies an executable and prepares files. Only the
second launches simulations.

```bash
bash VerificationTesting/run_tests.sh -j all --attempt-id 4201 --data-schema v2 --include-jkr --prepare-only
bash VerificationTesting/run_tests.sh -j all --attempt-id 4201 --data-schema v2 --include-jkr
```

Here `-j` limits simultaneous simulations across the whole queue. It
defaults to one. `all` selects one allowed logical CPU per physical
socket/core pair. On a four-core laptop, eleven ready jobs still start
at most four at once. Each job uses one thread. Growth stages stay
sequential within their job. Use `--executable` for an existing build
and `--data-format h5` with an HDF5-enabled v2 executable for HDF5.

Completed jobs can be skipped. A queue of zero can therefore indicate
previous output. Check `input.json`, `sim_output.txt`, `sim_errors.txt`
and `timing.txt` in the job directory. Preserve partial output and use
a new ID for a clean rerun. The verification queue has different reuse
rules from the production v2 restart workflow.

## Compare existing results

In this example 4200 is a trusted full v2 attempt and 4201 is the
candidate. These commands read existing trajectories and write reports.

```bash
python3 VerificationTesting/compare_attempts.py 4200 4201
bash VerificationTesting/plot_tests.sh --attempt-id 4201 --output plots_4201 --no-show
```

Alternatively, add `--compare-to 4200` to the launch command. If either
attempt contains a JKR directory the comparator expects both materials
in both attempts. Use `--skip-jkr` to explicitly restrict coverage to
the shared non-JKR cases. State that exclusion when reporting results.

The comparator writes to `testJobs/comparison_4200_4201/` by default.
Read `failures.txt` first. A case rejected during input validation can
have no rows in `errors.csv`. A zero exit requires at least one compared
stage and no failures. A failed plot command can also make the comparison
fail. `--no-plots` isolates the numerical checks.

### What counts as a mismatch?

The comparator checks stage lists, finite state and energy tables,
increasing times and frame counts. Two v2 attempts must also agree on
saved step indices and the saved random engine state. For numeric values
@f$a@f$ and @f$b@f$, the usual acceptance condition is

@f[
 |a-b| \leq \mathrm{atol}+\mathrm{rtol}\max(|a|,|b|).
@f]

| Field | Default criterion |
| --- | --- |
| Constants, position, velocity, spin, energies, momentum magnitudes and radii | Relative tolerance `1e-10`, absolute tolerance zero |
| Saved time | Relative tolerance `1e-8` with no absolute term |
| Group ID and geometric overlap count | Exact equality |

For example, comparing zero with @f$10^{-18}@f$ gives a relative error
of one. Inspect the units and absolute error before changing a tolerance.
A global `--atol` applies to fields with different dimensions.
Geometric overlaps count strict sphere intersections. Adhesive contact
can persist after particles separate.

`errors.csv` reports the largest absolute and relative differences per
case, stage and field. `first_frame` is the zero-based index of the
first failing sample. `step` gives the integration index when available.
`baseline_time_s` locates it in physical time. The maximum error may
occur much later. For example, with regular saves every 100 steps
starting at zero, frame 3 is step 300. Prefer the recorded step whenever
a final or debug save can break that spacing.

### Diagnose a failure before rerunning

| Symptom | First check |
| --- | --- |
| JSON parsing fails | Validate both input files with `python3 -m json.tool`. Preserve the original attempt while checking for truncation. |
| Different projectile or target names | Compare the paths below each configured `testData` root. Relocated absolute roots are allowed for matching relative fixture paths. The comparison does not establish file identity. |
| Fewer stages than expected | Check case-level failures, timing markers and growth progression. An unreadable case can fail before any stage is counted. |
| One extra v2 frame | Check the last physical time and schedule. `--allow-v2-final` permits one trailing v2 frame only when comparing against legacy. |
| First difference after continuation | Check step indices, saved RNG state and contact history. Reproduce with `check-restart` and `check-stage-io`. |

## Interpret the physics plots

Collision and growth plots reconstruct momentum vectors from particles.
Angular momentum includes orbital motion about a fixed origin and
intrinsic spin. A constant magnitude can hide a change of direction.
Read the normalized drift panels and their per-stage scales. Net initial
momentum can vanish in the center-of-mass frame, so the linear scale
uses the sum of individual momentum magnitudes.

Check within-group distances for welded motion. Inspect energy changes
around contact with the expected dissipation in mind. For recording
comparisons, dense output is interpolated onto sparse times within the
common time range. Inspect coverage and nearest-time gaps. The curves
include interpolation error and have no automatic pass threshold.

## Full physics regression

Start with `--list`. It checks whether existing attempts meet the full
profile. Confirm separately which revision, compiler settings and source
aggregates produced each reference. Record those details with the IDs.
A quick JKR attempt cannot serve as the full v2 baseline.

```bash
python3 VerificationTesting/full_regression.py --list
python3 VerificationTesting/full_regression.py -j all --legacy-baseline 4100 --v2-baseline 4101
```

Replace the sample baseline IDs with trusted ones. The second command
runs 20 candidate jobs and prints their new IDs. If references are
unavailable, `--fresh-baselines` instead builds the corrected pre-refactor
commit `a80e68c` from local Git history and runs 40 jobs including the
references. It requires the JSON headers in `external/json/single_include`.
Run one driver at a time per data directory.

To repeat only the comparisons, supply four distinct existing IDs.
Here 4202 and 4203 stand for the legacy and v2 candidates.

```bash
python3 VerificationTesting/full_regression.py --compare-only \
    --legacy-baseline 4100 --v2-baseline 4101 \
    --legacy-id 4202 --v2-id 4203
```

| Comparison | Stages | Interpretation |
| --- | ---: | --- |
| Legacy reference to legacy candidate | 15 | Shared collision, recording and growth cases |
| v2 reference to v2 candidate | 17 | Includes both full JKR cases |
| Legacy candidate to v2 candidate | 15 | Common frames with an optional extra final v2 frame |

The driver checks completion markers, expected model choices, stage sets,
at least 11 sparse or 51 other frames, and end times within 0.1 percent
of the requested duration. It checks v2 restart boundaries as well.
The three comparisons reuse candidate stages, so the 47 comparisons
do not require 47 simulations. Attraction-free contact is covered
separately by the interaction probe. Agreement with a reference can
preserve a known physics issue. See @ref decco_jkr_followups.

## Add a regression test

For a C++ test, add a focused fixture in `VerificationTesting/`,
register a `check-` target in `Collider/makefile` and include it in the
appropriate suite in `unit_tests.sh`. For Python, use a `test_*.py`
module with discoverable unittest cases. Exercise the failure condition
as well as the expected result. Use temporary directories for generated
outputs and verify that the selected suite actually runs the new check.
