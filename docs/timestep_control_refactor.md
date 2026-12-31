# Timestep control extraction

See @ref decco_integration_guide for the current CPU implementation.
The notes below describe the original extraction.

Base: master at `1caa5eb`, including the rigid-body dynamics extraction.
This replaces the earlier, unmerged timestep-control patch; apply only this version.

`Ball_group::calibrate_dt()` and `Ball_group::updateDTK()` now delegate to
`timestep_control.hpp/.cpp`. The module selects timestep and stiffness, updates
the planned step count, and selects the output interval. It owns no state.
Existing public signatures, formulas, thresholds, conversions, messages and
update order are preserved. The caller still decides when calibration runs;
these helpers do not independently enforce `dynamicTime`.

## Local validation

The new analytic fixtures cover elastic stiffness and timestep scaling, JKR's
critical-contact timescale and speed independence, adhesion-dominated timesteps,
the collapse-speed floor, the no-recalibration branch, initial and mid-run
scheduling, and the output-interval fallback. They call the helpers with both
values of `dynamicTime`; they do not simulate fixed or adaptive timesteps.

Build the test without running it:

```sh
make -C Collider objs/timestep_control_test
```

Run just the new checks, or all installed unit tests:

```sh
make -C Collider check-timestep-control
bash VerificationTesting/unit_tests.sh
```

The unit-test runner now requires this target instead of conditionally skipping
it. Patch preparation includes compilation and source comparison only; unit
tests and physics simulations are left for local execution. MPI, GPU and HDF5
configurations are not validated here.

## Remaining-step rounding correction

The follow-up rounding fix applies `ceil` to the full product of timestep ratio
and remaining step count, then converts to an integer. This retains fractional
ratios when dt increases or decreases and rounds partial remaining steps upward.
The existing `steps - Step` convention is unchanged, as are initial scheduling
and output-interval selection. The extra modeled duration from rounding is less
than one new timestep for valid positive inputs, apart from floating-point effects.

Tests cover larger, smaller and unchanged dt, fractional products, and zero
remaining steps. All active production calls in Collider currently pass Step=0;
the nonzero-Step calibration calls are commented out. These tests exercise the
rescheduling branch directly, not restart-loop or end-time integration behavior.

The existing fallback when the requested output interval is no larger than dt
also remains unchanged: it uses `floor(1 / dt)` as the skip count.
