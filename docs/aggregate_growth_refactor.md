# Aggregate growth extraction

Current behavior is documented in @ref decco_collision_guide. The historical
M=1 BAPA behavior below has been superseded. Use BPCA for fixed monomer growth.

Moves projectile creation and addition out of `Ball_group` into
`Collider/aggregate_growth.hpp/.cpp`. Existing public methods remain wrappers:

| Ball_group entry point | aggregate_growth function |
| --- | --- |
| verify_projectile | wait_for_projectile |
| BPCA_projectile_init | make_bpca_projectile |
| BCCA_projectile_init | make_bcca_projectile |
| BAPA_projectile_init | make_bapa_projectile |
| add_projectile | append_projectile |

The module handles growth-mode selection, projectile construction/loading,
collision placement, and the existing merge/initialization sequence. It makes
mutation of the target explicit through a `Ball_group&` parameter. The target
can be centered and its collision speed updated. This is a staged separation:
particle storage, copying, merging, and physical integration still belong to
Ball_group. No new owning class or destructor is introduced.

Random draws, force laws, timestep calibration, manual ownership semantics,
checkpoint waiting, and operation order are preserved. BAPA's existing repeated
placement for its one-particle case is deliberately retained. The only ancillary
change removes `inline` from the out-of-line definitions of setGroup, setRadii,
and setMass, so they can be called reliably from the new translation unit.
The makefile includes the module in simulation and regression-test builds.

## Verification

Base: master commit 7c8ec02.

- CPU build succeeded.
- All four existing C++ check targets passed (five executables):
  check-config-io, check-rigid-body, check-step-recording, check-collision-setup.
- All 12 Python unit tests passed.
- Built an unmodified executable before editing. Compared seeded, single-thread,
  non-JKR, non-welded growth to N=4 for BPCA, symmetric BCCA, BAPA with M=1,
  and BAPA with M=2. Duration was 0.00025 seconds per addition, 50 requested
  write intervals, seed 101, constant radii, relative speed 1 cm/s.
- Every saved position, velocity, spin and spin magnitude matched exactly.
  Energy and constants CSV files matched byte-for-byte.

The bound/group-ID columns did NOT match. Both executables write arbitrary IDs
for these non-welded runs: group is allocated with `new int[...]`, and these
initialization paths do not populate it before output. This predates the
extraction. The physical-state comparison explicitly excluded every eleventh
column (the group ID); it did not apply a numerical tolerance to other columns.
Fixing initialization of group IDs is a separate follow-up, especially before
relying on those IDs for loading/welding. Do not interpret this comparison as
proof that arbitrary group IDs are harmless in all modes.

External aggregate loading, randomized BAPA sizes, JKR, welded growth, MPI,
GPU and HDF5 were not exercised by the full-run comparison. Their growth
orchestration is moved without algorithm changes; broader validation remains
useful before relying on those paths.

## Run checks

If installed, `bash VerificationTesting/unit_tests.sh` runs the unit checks.
Otherwise:

```bash
make -C Collider check-config-io check-rigid-body check-step-recording check-collision-setup
python3 -m unittest discover -s VerificationTesting -p 'test_*.py' -v
```

Use fresh attempt IDs when rerunning the growth verification jobs to retain
baseline output. The next structural step remains explicit particle/contact
storage ownership and copy semantics; initialize group IDs in a separate fix
before depending on complete-file reproducibility.
