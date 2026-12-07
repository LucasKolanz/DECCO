# CPU simulation loop extraction

Base: master `88d8628` (simulation initialization extraction).

The CPU implementation of `Ball_group::sim_looper()` delegates to
`simulation_runner::run()` in `Collider/simulation_runner.hpp/.cpp`. The module
coordinates progress reporting, step dispatch, recording, buffer flushing, and
completion checks. It owns no state. The GPU loop is unchanged.

The original CPU loop body is retained with explicit Ball_group member access.
The public method still returns a boolean, accepts the same start step, and
executes `start_step <= Step < attrs.steps`. Thread selection remains in the
existing helper, and force calculations, motion integration, and recording
formats remain in their existing modules.

## Preserved run behavior

- The loop resets `num_writes` on entry and initializes rank/size, pair count,
  progress timing, and thread selection as before.
- Regular recording steps advance elapsed time by `dt * skip` before stepping.
  Debug mode also records intermediate steps, without advancing elapsed time on
  those intermediate steps. This behavior is preserved, not corrected here.
- The selected physics step records particles; the loop then records energy.
  Existing periodic buffer writes and resets retain their order and conditions.
- Energy and momentum accumulators reset after each recorded step.
- Aggregation completion checks connectivity. A retryable disconnected result
  increments the failure count and returns false before checkpoint creation.
  The existing fatal exit at the failure limit remains.
- Success writes a checkpoint and resets the connectivity failure count.
  Empty step ranges still perform completion handling. The loop does not gain
  a new final partial-buffer flush.

Callers must supply initialized particle/physics state, valid output data and
buffers, positive skip/thread settings, and valid timestep/reporting values.
Restart file loading stays outside this module.

## Regression tests

`VerificationTesting/test_simulation_runner.cpp` adds short CPU fixtures using
temporary CSV folders. A single force-free particle gives analytic positions,
energy, and momenta while exercising the actual loop. Cases check sparse
recording, a non-default start step with existing elapsed time, debug recording,
an empty range, and the tenth-interval buffer flush. Two-particle fixtures with
no timesteps check connected/disconnected aggregation completion and checkpoint
behavior. Tests exercise both the public wrapper and module entry point.

The resumed-start fixture tests loop bookkeeping, not restart file loading.
Fatal-exit, JKR-loop, GPU, and multi-process MPI behavior are not exercised by
these new fixtures. The extraction retains their existing dispatch/guards.

The target is included in `unit_tests.sh` and creates/removes a temporary folder:

```bash
# Compile only:
make -C Collider objs/simulation_runner_test

# Run locally:
make -C Collider check-simulation-runner
bash VerificationTesting/unit_tests.sh
```

Preparation checks: CPU loop body compared with the baseline after removing
explicit member qualification and whitespace; default CPU executable and test
executable compiled; shell syntax and patch checks passed. Unit tests and physics
simulations were not run. MPI/GPU/HDF5 builds were not compiled.
