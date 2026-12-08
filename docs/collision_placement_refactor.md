# Collision placement helper extraction

Base: master `2f95433` (overlap removal extraction).

This is step 1 of the agreed remaining refactor plan. The free functions
`is_touching()` and `moveApart()` now live in the `collision_setup` namespace.
Their original global entry points in `ball_group.cpp` remain as forwarding
functions, preserving the declarations and existing callers. These were never
Ball_group member functions.

`collision_setup::pos_and_vel_for_collision()` now calls the namespaced placement
helper directly. Calls between the extracted helpers are explicitly qualified
to avoid ambiguity with the compatibility functions through argument-dependent
lookup. No physics, integration, ownership, JKR, or GPU behavior is changed.

## Behavior retained

- `is_touching()` returns true for any strictly overlapping projectile/target
  particle pair. Exact touching returns false. Empty inputs return false.
- Separation uses ordinary displacement without periodic wrapping, and checks
  all cross-aggregate pairs regardless of group labels or welded mode.
- `moveApart()` translates every projectile particle by
  `-min(projectile.attrs.r_min, target.attrs.r_min) * projectile_direction` on
  each pass, repeating until no cross-aggregate pair overlaps.
- The cached radius minima are used as supplied. Direction is not normalized.
  Target positions, velocities, accelerations, spins, and diagnostics are unchanged.
  Projectile internal separations are preserved. Property and rigid-state caches
  are not refreshed, matching the original setup helper.
- The existing loop has no iteration limit. Overlapping inputs require positive
  cached minima and a finite nonzero direction; this extraction does not introduce
  validation, a new stopping rule, or support for stalled floating-point motion.

## Regression coverage

`VerificationTesting/test_collision_placement.cpp` checks separated, exactly
touching, overlapping, coincident, and empty inputs; overlap in the final pair;
both choices of the smaller aggregate radius; known multi-pass translations;
direction scaling; preservation of aggregate shape and unrelated state; and
repeated calls after separation. Both global compatibility functions and new
namespace functions are exercised. Welded fixtures confirm the existing geometric
behavior without rebuilding rigid state.

The new test is included in `VerificationTesting/unit_tests.sh`. The existing
collision-setup test continues to cover full placement workflows and legacy calls.

```bash
# Compile only:
make -C Collider objs/collision_placement_test objs/collision_setup_test

# Run locally:
make -C Collider check-collision-placement check-collision-setup
bash VerificationTesting/unit_tests.sh
```

Preparation checks: both extracted bodies compared with the baseline after call
qualification; default CPU executable, new placement test, and existing setup test
compiled; shell syntax and patch application checked. Unit tests and physics
simulations were not run. MPI/GPU/HDF5 builds were not compiled.

Next agreed step: move CPU step coordination into `simulation_runner`.
