# Initial force calculation extraction

Base: master `049842d` (JKR material/pair initialization extraction).

`Ball_group::init_conditions()` and `Ball_group::init_conditions_JKR()` now
delegate to `initial_forces`, declared in `Collider/initial_forces.hpp` and
implemented in `Collider/initial_forces.cpp`. This removes approximately 400
lines of initial force calculations from ball_group.cpp while preserving its
public API and existing callers.

The module owns no memory. It fills initial monomer accelerations and contact
state, computes initial energy/momentum contributions, and performs the existing
welded-group acceleration reduction for the spring/VDW model. JKR material and
reduced-pair initialization remain in `jkr_initialization`; force evaluation
during time integration remains in ball_group.cpp.

## Preserved behavior and preconditions

- Particle arrays, positions, velocities, spin, radii, masses, and inertias must
  already be initialized. Welded runs also need allocated group state and valid
  group IDs; JKR needs initialized material/pair arrays and orientations.
- Both initializers reset monomer accelerations but **add** to KE, PE, mom, and
  ang_mom. Callers still control when those diagnostic totals are reset.
- The spring/VDW path skips pairs inside the same welded group, updates distance
  history for other pairs, and reduces monomer accelerations to group values.
- JKR initializes contact directions in particle-local coordinates and stores
  NaNs for non-contact pairs. It does not update the spring-model distance history.
- All formulas, pair traversal, accumulation order, error messages, and existing
  model restrictions are retained. This includes the existing treatment of
  gravity and potential energy; this extraction is not a physics correction.

**Existing JKR limitation:** the initializer explicitly exits when both
`attrs.JKR` and `attrs.weld` are true. The recently supplied welded JKR
verification configurations therefore cannot complete on this base. They are
not evidence that welded JKR is supported. This patch preserves that restriction;
implementing and verifying welded JKR is separate work.

## Regression tests

`VerificationTesting/test_initial_forces.cpp` checks initial states only, with no
time integration or simulation output files:

- Unequal-mass spring contact, sliding force/torque, rolling torque, and total
  force/torque balance.
- Non-contact VDW attraction, the minimum-gap clamp (including exact touching),
  contact force composition, and packed pair-distance history.
- Skipping internal welded pairs and reducing forces between distinct groups.
- JKR contact force for both quartz and amorphous carbon using a prescribed
  contact radius and the independent indentation relation; local contact
  directions under particle rotations and clearing contacts after separation.
- Acceleration reset, diagnostic accumulation, and single-particle behavior for
  both models. The module entry points and public wrappers are both exercised.

The makefile includes `check-initial-forces`, also added to `unit_tests.sh`:

```bash
# Compile the regression executable without running it:
make -C Collider objs/initial_forces_test

# Run locally:
make -C Collider check-initial-forces
bash VerificationTesting/unit_tests.sh
```

Validation during preparation: function bodies compared to the base after
removing only explicit member qualification and whitespace; default CPU build
and regression executable compilation; shell syntax and patch checks.
Unit tests and physics simulations were not run. MPI/GPU/HDF5 configurations
were not compiled.
