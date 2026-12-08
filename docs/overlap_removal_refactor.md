# Overlap removal extraction

Base: master `c8f50e0` (aggregate metadata extraction).

`Ball_group::pushApart()` now forwards to
`particle_initialization::pushApart(const Ball_group&)`. This moves the remaining
geometric overlap-removal implementation alongside particle generation and
placement. The public const entry point is retained. As before, const does not
prevent mutation of the pointer-owned position and acceleration arrays.

There are no active calls to this helper in the current Collider sources.
This patch preserves the utility without enabling it in any initialization or
simulation path. Archived colliders are unchanged.

## Behavior retained

- All pairs are scanned using ordinary displacement, without periodic wrapping
  or welded-group filtering.
- Each positive overlap contributes a separation vector to `acc`. After a full
  pair scan, each affected particle moves along its accumulated vector by
  `0.1 * attrs.r_min`. This is geometric positioning, not physical integration;
  particle masses and the simulation timestep do not weight the displacement.
- `acc` is cleared on entry and used as temporary workspace. Positions can
  change, while velocities, angular motion, rigid state, energies, and aggregate
  property caches are not updated.
- The pair traversal, normalization, stopping condition, progress output, and
  temporary counter allocation remain unchanged.

The existing algorithm has no iteration limit or convergence guarantee. Positive
cached `r_min`, distinct particle centers, and nonzero accumulated vectors for
overlapping particles are required for the intended stepping behavior. Handling
coincident centers, cancellation, or stalled layouts would be a separate change.
It is not a rigid-body-aware relaxation routine.

## Regression tests

`VerificationTesting/test_overlap_removal.cpp` uses analytically chosen layouts:

- Touching and separated particles retain their positions while `acc` is cleared.
- Empty and single-particle states finish without displacement.
- Equal- and unequal-radius pairs separate in two known passes. Unequal masses
  retain equal geometric displacement, with welded mode both enabled and disabled.
- A particle with two perpendicular overlaps moves along the normalized vector
  sum; all three particles end separated after one pass.
- Repeated calls on separated particles do not move them further. Unrelated
  particle fields, rigid state, diagnostics, and caches remain unchanged.

The target is included in `VerificationTesting/unit_tests.sh`:

```bash
# Compile only:
make -C Collider objs/overlap_removal_test

# Run locally:
make -C Collider check-overlap-removal
bash VerificationTesting/unit_tests.sh
```

Preparation checks: extracted body compared against the baseline after member
qualification; default CPU executable and new test executable compiled; shell
syntax and patch application checked. Unit tests and physics simulations were
not run. MPI/GPU/HDF5 builds were not compiled.
