# Potential energy helper extraction

Base: master `9629bf4` (CPU simulation runner extraction).

`Ball_group::updatePE()` and `Ball_group::calc_noncontact_PE()` delegate to the
new `potential_energy` namespace in `Collider/potential_energy.hpp/.cpp`.
The effective-sphere `calc_group_noncontact_PE()` implementation also moves from
`collision_setup` into this module. Both existing public entry points remain as
forwarders, so eta-based collision setup keeps its existing call chain.

The module owns no storage. This groups the legacy aggregate energy helpers
without changing energy accumulation during initial-force or timestep-force
calculations. All three extracted bodies preserve their arithmetic and traversal.

## Existing conventions retained

- `updatePE()` replaces stored PE with the VDW sum and, for overlapping pairs,
  `kin * overlap^2 / 4`. Repeated calls recompute rather than accumulate.
- `calc_noncontact_PE()` returns VDW energy without changing stored PE. Despite
  its name, it includes overlapping pairs, but excludes elastic energy.
- Both particle helpers use `h_min` for overlapping particles. Positive gaps
  smaller than `h_min` are not clamped. Exact touching retains the existing
  singular expression; this patch adds no regularization.
- Both include every particle pair, including internal welded-group pairs.
  Gravity is omitted. These are legacy VDW/spring helpers, not JKR energy formulas.
- The effective-sphere estimate retains its effective radii and radius-based
  gap. Although it computes COM separation, the returned energy currently does
  not depend on that separation. It still uses the caller-supplied attributes.

These conventions differ from parts of the force code, including the elastic
coefficient and non-contact gap clamp. Consolidating the formulas would be a
physics change and is intentionally separate from this extraction.

## Regression tests

`VerificationTesting/test_potential_energy.cpp` checks analytic values for
unequal-radius pairs, overlapping and separated cases, a positive gap below
`h_min`, radius-exchange symmetry, all three pairs in a three-particle fixture,
translation invariance, and zero-/one-particle cases. It checks that queries
preserve stored PE, recomputation overwrites PE, and unrelated motion/history
and diagnostics remain unchanged. It also exercises the effective-sphere
estimate through the old and new entry points and verifies eta-based speed setup.

The target is included in `VerificationTesting/unit_tests.sh`:

```bash
# Compile only:
make -C Collider objs/potential_energy_test

# Run locally:
make -C Collider check-potential-energy
bash VerificationTesting/unit_tests.sh
```

Preparation checks: three extracted bodies compared with the baseline after
removing member qualification and whitespace; default CPU executable and test
executable compiled; shell syntax and patch application checked. Unit tests and
physics simulations were not run. MPI/GPU/HDF5 builds were not compiled.
