# CPU contact force extraction

For the current typed runner and its direct call to `pair_interactions::accumulate`,
see @ref decco_interaction_guide. The following describes the earlier extraction.

Base: master `f46a647` (aggregate transformation extraction).

The CPU spring/van der Waals pair-force phase moves from
`Ball_group::sim_one_step()` to `contact_forces::accumulate()`, in
`Collider/contact_forces.hpp/.cpp`. This removes roughly 270 lines from the step
method and leaves its phase ordering explicit:

1. Advance half-step velocities and positions.
2. Accumulate this rank's pair forces, torques, and optional potential energy.
3. Perform the existing MPI reductions when enabled.
4. Reduce monomer accelerations to welded groups when enabled.
5. Complete velocities, record if requested, and advance the write count.

The module owns no storage and performs no MPI calls, time integration, or output.
The public Ball_group API and callers are unchanged. JKR and GPU step
implementations are unchanged.

## Preserved behavior

- Pair indexing, rank-strided traversal, OpenMP thread selection, and array/scalar
  reductions retain their existing structure. Local aliases expose the same
  particle arrays and PE scalar to the extracted code. Attributes and group IDs
  are explicitly shared in the OpenMP clause, replacing implicit member access.
- Accelerations and PE are accumulated, not reset. The preceding half step
  clears accelerations; diagnostic reset policy remains with existing callers.
- PE is evaluated only on write steps. Force evaluation and distance-history
  updates still occur on other steps.
- `kin` applies while distance decreases; `kout` applies when distance increases
  or stays equal. Friction continues to use full-step `vel`/`w`.
- Pairs within the same welded group are skipped, including their history update.
- The non-contact gap clamp, rolling/sliding formulas, disabled gravity and
  viscous terms, and potential-energy conventions are preserved.

The caller must supply initialized particle arrays and pair history, valid group
IDs for welded runs, a positive thread count, and a valid rank/size pair. The
routine produces rank-local contributions; callers must reduce these before
completing motion. OpenMP floating-point reduction order can vary, as before.

## Regression tests

`VerificationTesting/test_contact_forces.cpp` supplies default-CPU fixtures for:

- Loading/unloading force magnitudes, including equal-distance history, with
  unequal masses and seeded acceleration/energy accumulators.
- Conditional PE accumulation, force balance, sliding and rolling torques, and
  total orbital-plus-spin torque balance.
- VDW attraction, clamping near/exactly at contact, and contact force composition.
- Filtering internal welded pairs and preserving skipped distance history.
- One-thread evaluation compared with two-thread evaluation and manually summed
  rank-local partitions, including ranks with no pairs. These partition checks
  do not invoke or validate actual MPI communication.
- The public step wrapper at dt=0, single-particle behavior, and unchanged
  recording buffers, write count, and unrelated diagnostics.

`check-contact-forces` is included in `unit_tests.sh`:

```bash
# Compile without running:
make -C Collider objs/contact_forces_test

# Run locally:
make -C Collider check-contact-forces
bash VerificationTesting/unit_tests.sh
```

Preparation checks: extracted force code matches the base after whitespace
normalization and the explicit OpenMP shared-variable additions; surrounding
step code is unchanged; the default CPU executable and test executable compile;
shell syntax and patch checks pass. Unit tests and physics simulations were
not run. MPI/GPU/HDF5 builds were not compiled.
