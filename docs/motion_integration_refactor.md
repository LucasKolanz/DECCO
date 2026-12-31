# Motion integration extraction

See @ref decco_integration_guide for the current CPU implementation.
The notes below describe the original extraction.

Base: master `47517c5` (initial force extraction).

`Ball_group::half_step_updates()` and `Ball_group::advance_velocities()` now
delegate to `motion_integration`, in `Collider/motion_integration.hpp/.cpp`.
The module updates independent particles and reconstructs welded-particle motion
from `RigidBodyState`. It owns no storage, calculates no forces, and performs no
recording. Public method signatures and existing call sites are unchanged.

This gives the existing step sequence an explicit motion component:

1. Compute half-step velocities, advance positions (and welded orientations),
   and reset accelerations.
2. Recompute forces and accelerations using the existing force code. For welded
   motion, reduce monomer forces/torques to group accelerations.
3. Complete velocities using the new accelerations.
4. Record through the existing `full_step_updates()` wrapper when requested
   and on rank zero.

The half-step function leaves full-step velocities unchanged. The velocity
completion function leaves positions and half-step velocities unchanged.
Neither function changes KE, PE, momentum totals, output buffers, output counts,
or simulation time. Callers remain responsible for those values.

## Scope

The function bodies retain their formulas, operation order, welded/non-welded
branches, and calls into `RigidBodyState`. Quaternion integration and rigid-body
storage stay in `rigid_body_state`; force-to-group reduction stays in
`rigid_body_dynamics`. The surrounding `full_step_updates()` recording wrapper
stays in ball_group.cpp.

This only extracts the two existing shared methods. It does not rewrite the
separate JKR/GPU step implementations or enable additional JKR support.

## Regression tests

`VerificationTesting/test_motion_integration.cpp` adds analytic fixtures for:

- Two independent particles with nonzero translational/angular accelerations
  and different endpoint accelerations. Checks the half-step, position update,
  acceleration reset, and completed velocities.
- Two welded groups with interleaved particle membership, nonidentity initial
  orientations, translation, and angular acceleration. Checks world/body frame
  reconstruction, group selection, and fixed body offsets.
- Zero-duration updates in both modes.
- Unchanged output buffers, diagnostic totals, write count, and elapsed time.

The fixtures call both module functions and public wrappers. Existing
`test_rigid_motion.cpp` and `test_step_recording.cpp` continue to cover longer
rigid trajectories and recording behavior.

The makefile adds `check-motion-integration`, included in `unit_tests.sh`:

```bash
# Compile without running:
make -C Collider objs/motion_integration_test

# Run locally:
make -C Collider check-motion-integration
bash VerificationTesting/unit_tests.sh
```

Preparation checks: both moved bodies match the base after removing explicit
member qualifiers and whitespace; default CPU executable and new regression
executable compile; shell syntax and patch checks pass. Unit tests and physics
simulations were not run. MPI/GPU/HDF5 configurations were not compiled.
