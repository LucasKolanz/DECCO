# Timestep control extraction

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

## Existing scheduling issue retained

The mid-run calculation casts the timestep ratio before multiplying:

```cpp
steps = static_cast<unsigned long long>(old_dt / new_dt) * (steps - Step) + Step;
```

When the timestep increases, the ratio becomes zero after conversion, leaving
`steps == Step`. This can prematurely end a run. Ratios greater than one also
lose their fractional part. The regression check characterizes the current
behavior; passing it does not establish accurate physical end-time scheduling.
A separate correction should define the intended end time and rounding policy,
with cases for increasing/decreasing dt and output timestamps.

The existing fallback when the requested output interval is no larger than dt
also remains unchanged: it uses `floor(1 / dt)` as the skip count.
