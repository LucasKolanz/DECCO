# Rigid-body dynamics extraction

See @ref decco_rigid_guide for the current implementation and worked examples.

Based on master at `6ddea74`.

`rigid_body_dynamics.hpp/.cpp` now handles the conversion from monomer state
and forces into rigid-body state. The six existing `Ball_group` methods remain
public delegates, so their callers do not change:

- `init_weld_vectors`: initialize frames, offsets, masses, inertia and velocities.
- `set_group_masses`: sum monomer masses by group.
- `calc_offsets_coms`: calculate centers of mass and body-frame offsets.
- `group_vel_from_monomer`: reconstruct group translation.
- `group_w_from_monomer`: reconstruct group angular velocity from angular momentum.
- `group_accs_from_monomer`: reduce forces and torques and calculate accelerations.

The new module owns no storage. `RigidBodyState` still stores and advances rigid
bodies, while `Ball_group` retains monomer storage and simulation orchestration.
The extraction preserves formulas, summation order, initialization order,
intrinsic monomer torque, gyroscopic acceleration and the half-step predictor.
It makes no intended physics change.

The patch also fixes one compilation error already present in the base:
`aggregate_growth::make_bcca_projectile` must use `target.attrs.weld` instead of
the unqualified `attrs.weld`. This retains the welded/non-welded group-selection
behavior added in `6ddea74`.

## Added checks

`VerificationTesting/test_rigid_dynamics.cpp` uses analytic fixtures for unequal
monomer masses, multiple groups, repeated initialization, body/world offsets,
linear and angular velocity, orbital plus intrinsic torque, gyroscopic
acceleration, and the half-step predictor in identity and rotated frames.
It does not run a simulation.

Build the new test without executing it:

```sh
make -C Collider objs/rigid_dynamics_test
```

Run only the new test locally:

```sh
make -C Collider check-rigid-dynamics
```

The new target is also included in the existing full unit-test runner:

```sh
bash VerificationTesting/unit_tests.sh
```

The patch preparation uses compile-only and source-diff checks. Unit tests and
physics simulations are intentionally left for local execution.
