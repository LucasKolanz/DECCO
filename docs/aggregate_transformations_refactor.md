# Aggregate transformation extraction

Base: master `702c19d` (motion integration extraction).

Eight setup helpers now delegate from `Ball_group` to the
`aggregate_transformations` namespace, implemented in
`Collider/aggregate_transformations.hpp/.cpp`:

| Method | Existing behavior |
| --- | --- |
| `move` | Translate all particle positions by a vector. |
| `to_origin` | Translate positions so the mass-weighted aggregate COM is at the origin. |
| `kick` | Add the same linear velocity to every particle. |
| `spin` | Add orbital velocity about the aggregate COM and intrinsic particle spin. |
| `wspin` | Apply that spin to particles with the selected group ID. |
| `rotAll` | Rotate positions, velocities, and spins about the origin. |
| `zeroVel` | Clear particle linear velocities. |
| `zeroAngVel` | Clear particle angular velocities. |

This groups transformations used during setup and growth separately from
property measurements, force calculations, and timestep integration. The public
Ball_group signatures, existing callers, operation order, and logging remain
unchanged. The module owns no storage. Collision-specific offset calculation
remains in its existing location.

## Preserved semantics

`spin`, `wspin`, and `to_origin` use the existing `getCOM()` implementation,
which requires a current, positive `attrs.m_total`. In particular, `wspin`
selects particles by group ID but uses the COM of the **entire Ball_group**,
not the COM of the selected subgroup. An absent group ID changes no particles.

`rotAll` uses the origin as its pivot and takes radians, with the existing
lowercase `x`, `y`, or `z` axis argument. It changes positions, velocities, and
spins only; it does not rotate accelerations or particle quaternions.

The legacy methods are const-qualified while mutating pointer-owned particle
arrays. The module preserves that interface using `const Ball_group&`.
This extraction does not redesign ownership or const-correctness.

These are particle setup operations, not a way to transform all live integrator
state. They do not refresh half-step velocities, accelerations, cached rigid-body
state, or energy/momentum diagnostics. Existing callers retain responsibility
for initialization/recalculation after transforming particles. This patch adds
no JKR behavior and changes no force laws.

## Regression tests

`VerificationTesting/test_aggregate_transformations.cpp` covers unequal-mass
centering, translation and pair-distance invariance, the expected momentum
increment from a kick, independent linear/angular velocity resets, spin about
the aggregate COM, subgroup selection, absent group IDs, and quarter-turns plus
inverse rotations around all three axes. It also checks that auxiliary state
and diagnostic totals are unchanged, and exercises both the public wrappers
(including const calls) and module functions.

The makefile adds `check-aggregate-transformations`, included in `unit_tests.sh`:

```bash
# Compile only:
make -C Collider objs/aggregate_transformations_test

# Run locally:
make -C Collider check-aggregate-transformations
bash VerificationTesting/unit_tests.sh
```

Preparation checks: all eight moved bodies match the base after removing only
explicit member qualifiers and whitespace; the default CPU executable and new
test executable compile; shell syntax and patch checks pass. Unit tests and
physics simulations were not run. MPI/GPU/HDF5 configurations were not compiled.
