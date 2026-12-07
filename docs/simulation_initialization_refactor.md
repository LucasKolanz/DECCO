# Simulation initialization workflow extraction

Base: master `f46a647` plus the previously delivered `contact_forces_refactor.patch`.
Apply that patch first if it is not already in your checkout. This patch does
not include the contact-force changes again.

Six Ball_group methods now delegate to `simulation_initialization`, implemented
in `Collider/simulation_initialization.hpp/.cpp`:

- `relaxInit`: restart checks, loading, velocity reset, and relaxation setup.
- `colliderInit`: two-cluster preparation, calibration, and shared setup.
- `aggregationInit`: new-growth versus loaded/restarted aggregate setup.
- `customInit`: the existing hardcoded three-particle setup.
- `simInit_cond_and_center`: centering, initial-force dispatch, and output prefix.
- `sim_init_two_cluster`: loading, group assignment, positioning, and merging.

The module owns no storage. Constructors, allocation/copy/merge methods, the
simulation loop, and public method signatures remain in Ball_group. File parsing
and restart helpers stay with the existing configuration/IO code; physical
initialization stays with the existing particle, rigid-body, and force modules.
The new module coordinates those operations.

## Preserved behavior

This is an extraction, not a reordering of startup. All six function bodies
retain their calculations and calls, with explicit access through a Ball_group
reference. In particular:

- The different calibration order in fresh versus loaded aggregation is kept.
- Non-welded fresh growth still initializes group IDs to zero.
- Two-cluster setup still merges the target before the projectile.
- The shared stage centers only systems with more than one particle, before
  calculating initial forces and energy/momentum contributions.
- Diagnostic totals accumulate as before. Output naming appends a suffix when
  requested, including on repeated calls; no new idempotence/reset policy is added.
- Existing restart/file side effects, completion exits, unsupported relaxation
  restart behavior, and JKR restrictions are unchanged.
- The custom setup retains its current constants and initialization choices.

## Regression coverage

`VerificationTesting/test_simulation_initialization.cpp` tests the shared stage
through its public wrapper and module entry point. Fixtures cover unequal-mass
centering, centering before angular-momentum accumulation, ordinary and welded
spring/VDW initialization, existing non-welded JKR dispatch, the single-particle
no-centering exception, prefix enable/disable/repetition, accumulation on repeated
calls, and unchanged timestep/output bookkeeping and half-step arrays.

These fixtures do not run file-based relax, collision, aggregation, or custom
startup end to end. Existing configuration/IO, collision-setup, particle, and
force tests cover their constituent operations; full startup/restart verification
still requires local jobs and saved inputs. No new JKR capability is introduced.

The target is included in `VerificationTesting/unit_tests.sh`:

```bash
# Compile only:
make -C Collider objs/simulation_initialization_test

# Run locally:
make -C Collider check-simulation-initialization
bash VerificationTesting/unit_tests.sh
```

Preparation checks: all six extracted bodies compared with the baseline after
removing member qualification and whitespace; default CPU executable and new
test executable compiled; shell syntax and patch application checked. Unit tests
and physics simulations were not run. MPI/GPU/HDF5 builds were not compiled.
