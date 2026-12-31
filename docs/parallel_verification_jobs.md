# Parallel local verification jobs

See @ref decco_verification_guide for test selection and interpreting reports.

The following commands are alternatives. Each launches simulations.
Choose a fresh attempt ID for each new result set.

```sh
bash VerificationTesting/run_tests.sh -j 4 --attempt-id 2
# Use all allowed physical cores for the 11-job profile
bash VerificationTesting/run_tests.sh -j all --data-schema v2 --include-jkr --attempt-id 3
# Positional count is also accepted
bash VerificationTesting/run_tests.sh 4 --attempt-id 2
```

Default concurrency is one and the default attempt ID remains 1. Use a new
attempt ID to retain previous results. Keep plot_tests.sh's attempt ID in sync.
Each simulation is single-threaded and pinned using Linux taskset to one allowed
logical CPU on a distinct physical core. SMT siblings are not assigned together.
Requests exceeding available physical cores fail before preparation. Affinity
restricts these jobs, but does not reserve cores against unrelated programs.

The runner builds once, prepares the welding, collision, growth and recording
suites sequentially, then runs one shared queue of individual simulation jobs.
This avoids simultaneous make commands and separate per-suite concurrency limits.
Growth stages stay sequential within their simulation. Both schemas have nine
standard jobs. Explicitly requesting quick or full JKR adds two v2 jobs.
Big-box and large welding cases remain excluded.

Options:

- `--data-dir PATH`: override the configured data root for every suite.
- `--executable PATH`: use an existing executable instead of building.
- `--prepare-only`: validate and prepare all cases without running simulations.

Each job retains sim_output.txt and sim_errors.txt in its own directory. Completed
jobs are skipped according to the generators' existing timing marker convention.
Partial runs are rejected. A failed simulation stops new launches, terminates
other active simulations, and returns a nonzero status. Ctrl-C/SIGTERM also
terminates active simulation process groups; partial results are retained.
Successful process exit and output-file presence are not physics validation.

The generators accept `--job-list FILE` with `--run --compute local` to append
prepared job folders as JSON lines instead of executing them. Existing direct
local and Slurm usage is retained; run_tests.sh itself is a local Linux runner.
The welding generator now accepts --executable and --data-dir as well.

Run `bash VerificationTesting/unit_tests.sh python` for tests of physical
core selection, concurrency, affinity, logs, failure cleanup and job preparation.
