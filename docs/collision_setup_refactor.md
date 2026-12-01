# Collision setup extraction

Base commit: `6e5a11c2f18dd9ff03216054b52f9ee87fd81e83` (the merged step-recording refactor).

Six related functions now live in `Collider/collision_setup.hpp/.cpp`:

- Selecting an explicit, temperature-sampled, or eta-based collision speed.
- The existing inter-group potential-energy estimate used by eta selection.
- Choosing the collision direction and positioning the projectile and target.
- Sampling an impact offset that intersects the target.

`Ball_group` retains all existing public method signatures, including the
one-argument and two-argument setup overloads. Its methods delegate to the new
module. No caller migration or input/output format change is required.

These are namespace functions because they own no independent state. The helper
receives the attributes and projectile/target objects it needs. The owning
`Ball_group` object is no longer implicitly available to these routines.
Basic transformations (`move`, `kick`, `offset`), overlap helpers, initialization
workflows, particle creation, and actual force/integration routines remain where
they were. This does not complete the entire class decomposition.

## Behavior retained

The speed-selection precedence remains positive eta, then positive temperature,
then the explicit speed. Temperature sampling still uses the existing RNG. The
same random calls occur in the same order, and the existing formulas, effective
radius estimates, placement rules, and error handling are preserved. Velocity
kicks are additive; the helper does not silently zero existing velocities.

No physical model corrections or changes to particle memory ownership are part
of this patch. In particular, the existing eta formula is moved as-is.

## Applying and testing

From your updated main branch with a clean working tree:

```bash
git switch -c refactor/collision-setup
git apply --check ~/Downloads/collision_setup_refactor.patch
git apply ~/Downloads/collision_setup_refactor.patch
make -C Collider -j2
make -C Collider check-config-io check-rigid-body check-step-recording check-collision-setup
```

The new target captures verbose setup output and displays it on failure. If you
keep source snapshots alongside jobs, include the new `collision_setup.hpp/.cpp`
files; the makefile now compiles this module for both existing executable targets.

## Validation

- Default CPU executable builds and links.
- All three earlier regression targets pass.
- 128 seeded setup cases cover collider/BPCA/BCCA/BAPA, specified/random offsets,
  single particles/multi-particle groups, both public overloads, explicit/thermal/
  eta speeds, and eta-over-temperature precedence.
- Assertions check relative speed, zero total momentum for initially stationary
  inputs, absence of initial overlap, and the fixed collider approach direction.
- The same fixture was compiled against the original base-commit implementation.
  All 1,472 lines of sampled speed, position, and velocity output match the new
  implementation byte-for-byte at 17-digit precision. Diagnostic output matches
  too. The make target does not automatically rebuild the baseline revision.

These tests exercise setup, not full growth runs or contact collisions. HDF5,
MPI, and GPU configurations were not validated. No remote changes were pushed.
