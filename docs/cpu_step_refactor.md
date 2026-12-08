# CPU step coordination extraction

Base: master `5dd204c` (collision placement helper extraction).

This is step 2 of the agreed remaining refactor plan. The ordinary CPU
`Ball_group::sim_one_step()` delegates to `simulation_runner::step()`. The CPU
run loop calls the new entry point directly on its non-JKR path. The JKR method
and GPU implementations remain unchanged.

The extracted function retains the original order:

1. Obtain MPI rank and size.
2. Predict half-step velocities and advance positions, clearing accelerations.
3. Accumulate pair forces and update pair-distance history.
4. Perform the existing MPI acceleration and potential-energy reductions.
5. Reduce monomer forces/torques into rigid-body accelerations when welded,
   retaining the `use_half_step=true` argument.
6. Call the existing `full_step_updates()` compatibility method to complete
   velocities and conditionally record particles/diagnostics on rank zero.
7. Increment `num_writes` after the requested rank-zero recording.

`full_step_updates()` remains implemented directly in Ball_group, as agreed.
Force and motion modules keep their responsibilities and arithmetic. The extracted
step does not advance elapsed simulation time, recalibrate dt, write energy-buffer
rows, flush files, or reset diagnostic accumulators; those remain run-loop duties.
The step index is still passed through to rigid-body reduction diagnostics.

The new entry point is guarded by `#ifndef GPU_ENABLE`, matching the existing CPU
runner. It is for the ordinary spring/VDW path; callers still select JKR separately.

## Regression coverage

`VerificationTesting/test_cpu_step.cpp` uses known single-step results for two
particles, either independent or in separate one-particle rigid bodies. Fixtures
exercise both the facade and new module entry points, contact and non-contact
forces, and recording enabled/disabled. Nonzero initial linear/angular
accelerations verify half-step prediction and clearing before force evaluation.

The contact fixture starts separated and becomes overlapping during prediction,
so the expected force requires force evaluation at the new positions. Different
loading/unloading stiffnesses also check that previous-distance history survives
until force evaluation. Checks cover final and half-step motion, new accelerations,
rigid-body force reduction, updated distances, recorded completed velocities,
diagnostic accumulation, buffer slot selection, and recording-counter timing.
Elapsed time and energy-buffer rows must remain unchanged.

The existing runner test also compiles against the new direct call and continues
to cover cadence, completion, and output flushing when run locally. The new test
is included in `VerificationTesting/unit_tests.sh` and uses a temporary directory.

```bash
# Compile only:
make -C Collider objs/cpu_step_test objs/simulation_runner_test

# Run locally:
make -C Collider check-cpu-step check-simulation-runner
bash VerificationTesting/unit_tests.sh
```

Preparation checks: extracted CPU step compared with the baseline after member
qualification; default CPU executable, new step test, and existing runner test
compiled; shell syntax and patch application checked. Unit tests and physics
simulations were not run. MPI/GPU/HDF5 builds were not compiled; MPI reductions
were preserved by source comparison, not runtime verification.

Next agreed step: move constructor simulation-type dispatch into
`simulation_initialization`.
