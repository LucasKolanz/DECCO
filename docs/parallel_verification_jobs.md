# Parallel local verification jobs

Run up to four simulations globally across the enabled suites:

```sh
bash VerificationTesting/run_tests.sh -j 4 --attempt-id 2
# Positional count is also accepted:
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
Growth stages stay sequential within their simulation. The previously disabled
big-box and large welding cases remain excluded. Edit the suites list in
VerificationTesting/run_verification_jobs.py to adjust the enabled cases.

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

Tests: test_parallel_verification.py covers physical-core selection, global
concurrency, affinity, logs and failure cleanup with fake executables/mocks.
A deferred-queue test is added to test_verification_jobs.py. They are discovered
by unit_tests.sh. Python and shell syntax were checked; unit tests and simulations
were not run during preparation, as requested.
