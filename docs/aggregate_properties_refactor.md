# Aggregate properties extraction

Base: master `9d3e4c7`, including timestep rounding and recording plots.

Thirteen existing Ball_group methods now delegate to `aggregate_properties`:
`getMass`, `getCOM`, `getVCOM`, `getRadius`, `getRmin`, `getRmax`, `getMmin`,
`getMmax`, `calc_momentum`, `calc_group_mass`, `calc_group_com`,
`calc_group_moi_world`, and `calc_group_moi_local`.

The module owns no storage. Read-only calculations take a const Ball_group
reference; the three existing cache-refresh methods take a mutable reference.
The public Ball_group signatures and callers remain unchanged. Formula and
summation order are preserved; this extraction does not change physics.

## Preserved behavior and preconditions

- `getMass` resets and updates `attrs.m_total`; COM and VCOM use this cached mass.
  Callers must keep it current and positive. Their existing failure path remains.
- `getRmin` and `getRmax` refresh the corresponding cached attributes.
- Multi-particle `getRadius` returns maximum particle-center distance, without
  adding monomer radii. The single-particle case returns R[0] regardless of center.
  This is the existing helper convention, not a new definition of surface extent.
- Group COM requires a nonempty group with positive mass. Mass of a missing group
  is zero. Radius and extrema require at least one particle.
- Inertia includes spherical self-inertia and orbital contributions; the world
  method uses the supplied center, while the local method uses stored body offsets.
- Ownership, allocation, group initialization, force evaluation, and stepping are
  unchanged. Single-monomer mass/inertia formula helpers remain in Ball_group.

## Validation

Source comparison confirms all extracted bodies match after state qualification.
The analytic test covers unequal masses, multiple groups, caches, extrema,
COM velocity and momentum, both radius conventions, off-diagonal inertia,
rotated body coordinates, singleton inertia, and translation invariance.
It is included in `VerificationTesting/unit_tests.sh`.

Build without executing tests:

```sh
make -C Collider objs/aggregate_properties_test
```

Run locally:

```sh
make -C Collider check-aggregate-properties
bash VerificationTesting/unit_tests.sh
```

Unit tests and physics simulations are intentionally not run during patch
preparation. The default CPU test target is compiled; GPU/MPI/HDF5 builds are
not validated here.
