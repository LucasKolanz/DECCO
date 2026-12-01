# Per-step recording extraction

Base commit: `7782ea5e7b6b1f30132dde13b163d66fa2615cd7` (the merged rigid-body refactor).

The motion-only part of `Ball_group::full_step_updates()` is now available as
`advance_velocities()`. The original public method remains a compatibility
wrapper: it advances velocities, then records only on requested rank-zero steps.
This applies to both ordinary particles and welded groups.

`simulation_io` now provides:

| Function | Responsibility |
| --- | --- |
| `record_particle` | Fill one particle's 11 columns and add its kinetic energy and momenta to the current accumulators. |
| `record_particles` | Record all particles in the original iteration order. |
| `record_energy` | Fill the six energy/momentum columns for the latest completed particle record. |

The CPU JKR routine calls the same particle-recording helper at its original
point inside the particle loop. CPU and GPU simulation loopers share the energy
row helper. The GPU-specific particle recording code remains unchanged (it
currently has different group-column behavior).

## Preserved behavior

Particle records use slot `attrs.num_writes`. Energy records use slot
`attrs.num_writes - 1`, after the simulation step increments the count. The new
helpers do not increment counts, reset diagnostics, flush buffers, or advance
motion. Existing write-step/rank guards, counter updates, diagnostics resets,
and flush timing remain in their original locations. Output formats and input
settings are unchanged. No existing caller needs to adopt the new API.

This is a focused extraction. Output scheduling and flushing still belong to the
simulation loop; potential energy is still calculated with the forces. The IO
module still operates on the state owned by `Ball_group`.

## Applying and testing

From your updated main branch with a clean working tree:

```bash
git switch -c refactor/step-recording
git apply --check ~/Downloads/step_recording_refactor.patch
git apply ~/Downloads/step_recording_refactor.patch
make -C Collider -j2
make -C Collider check-config-io check-rigid-body check-step-recording
```

Validation completed:

- Default CPU executable builds and links.
- Existing configuration/IO and rigid-body tests pass.
- New recording tests check ordinary and welded paths, skipped/non-root writes,
  all particle columns, buffer-slot boundaries, additive kinetic-energy and
  momentum diagnostics, unchanged counters, and the separate energy record.
- The recording fixture was also linked against the base commit's original
  `ball_group.cpp`. Printed particle buffers and diagnostic values match the
  refactored implementation byte-for-byte at 17-digit precision. `BASELINE`
  disables checks for the newly introduced entry points only; the compatibility
  wrapper checks run in both builds.

The baseline comparison was performed during development; the make target runs
assertions against expected results and does not rebuild an older revision.
HDF5, MPI, GPU execution and full JKR/contact-collision runs were not validated.
No remote branch has been pushed.
