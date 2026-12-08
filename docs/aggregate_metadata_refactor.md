# Aggregate metadata extraction

Base: master `396cb45` (speed estimation extraction).

The implementations of `Ball_group::calc_helpfuls()`, `count_num_groups()`, and
`set_num_groups()` move into the existing `aggregate_properties` module. Their
public Ball_group entry points remain forwarding wrappers, including the default
`includeRadius=true` argument. No storage ownership or physics changes.

This completes the grouping of aggregate measurements with the code that refreshes
their cached values. `calc_helpfuls()` retains its order: radius extrema, total
mass, maximum speed, optional aggregate radius, then `soc`. In particular, mass
is refreshed before calculating COM. Maximum speed still uses the timestep
module through the existing facade, including the previous `soc` value for its
low-speed warning policy.

## Behavior retained

- `includeRadius=false` preserves `initial_radius` while refreshing the other
  caches. `soc` is always recomputed as `4*r_max + initial_radius`.
- For multiple particles the existing radius is the largest particle-center
  distance from COM, without adding the monomer radius. A single particle uses
  its own radius. This patch does not change that convention.
- Cache refresh requires nonempty initialized particle arrays and positive total
  mass when radius is recomputed. It does not refresh `num_groups`, energy, forces,
  collapse speed, or rigid state.
- Group counting counts distinct labels, including sparse or negative labels.
  It does not renumber or validate them. This does not make those labels valid
  rigid-array indices; callers still need contiguous indices where required.
- `count_num_groups()` leaves the count cache alone; `set_num_groups()` stores
  and returns it. Neither resizes rigid-body arrays. Both support empty groups.

## Regression tests

`VerificationTesting/test_aggregate_metadata.cpp` checks stale-cache replacement,
mass-weighted COM/radius, preservation of radius when requested, refreshed `soc`,
translation invariance, the one-particle radius special case, and preservation of
particle state and unrelated diagnostics. Group-count checks cover repeated,
sparse, negative, and empty labels, query/cache distinctions, and unchanged rigid
storage. Both existing and extracted entry points are covered.

The target is included in `VerificationTesting/unit_tests.sh`:

```bash
# Compile only:
make -C Collider objs/aggregate_metadata_test

# Run locally:
make -C Collider check-aggregate-metadata
bash VerificationTesting/unit_tests.sh
```

Preparation checks: all three extracted bodies compared with the baseline after
member qualification; default CPU executable and new test executable compiled;
shell syntax and patch application checked. Unit tests and physics simulations
were not run. MPI/GPU/HDF5 builds were not compiled.
