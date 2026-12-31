# Welded rigid-body state extraction

See @ref decco_rigid_guide for the current implementation and worked examples.

Base commit: `a669b34b592923499a1e83d802b0a394a707cd0c` (includes the merged configuration/IO refactor).

`Ball_group` now owns one `RigidBodyState rigid` value instead of maintaining
12 separate welded-group vectors. `RigidBodyState` owns allocation, storage
release, group-level half/full integration steps, and spin angular momentum
calculation. Vector copies use the component's normal value semantics. Existing
`Ball_group` method signatures remain available and delegate where appropriate.

The component has no pointer or reference back to `Ball_group`. It works on its
own data. Monomer storage, group membership, monomer-to-group reductions, inertia
initialization, force calculation, and reconstruction of monomer motion remain
in `Ball_group`. Input/runtime attribute separation is deferred because its copy
rules are coupled to growth and restart logic.

## C++ member migration

Direct users of the old public vectors must use these names. All matching callers
in the repository were updated. Simulation input and output formats are unchanged.

| Previous member | New member |
| --- | --- |
| `group_pos` | `rigid.pos` |
| `group_vel` | `rigid.vel` |
| `group_velh` | `rigid.velh` |
| `group_acc` | `rigid.acc` |
| `group_q` | `rigid.q` |
| `group_w` | `rigid.w` |
| `group_wh` | `rigid.wh` |
| `group_aacc` | `rigid.aacc` |
| `group_mass` | `rigid.mass` |
| `group_offset_body` | `rigid.offset_body` |
| `group_moi_body` | `rigid.moi_body` |
| `group_moi_inv_body` | `rigid.moi_inv_body` |

The `group` array still maps monomers to group indices. `offset_body` is indexed
by monomer, while all other component vectors are indexed by group. Call
`allocate_weld_group()` when allocating through `Ball_group` so `attrs.num_groups`
and vector sizes remain consistent. As before, callers must initialize physical
values after allocation. Public vectors must retain consistent sizes.

This does not change the existing raw-pointer copy/ownership behavior of the
rest of `Ball_group` or make that entire class safe for arbitrary value copying.
The independent ownership guarantee applies to `RigidBodyState`'s vectors.

## Applying and checking

From a clean checkout containing the first merged refactor:

```bash
git switch -c refactor/rigid-body-state
git apply --check ~/Downloads/rigid_body_refactor.patch
git apply ~/Downloads/rigid_body_refactor.patch
make -C Collider -j2
make -C Collider check-config-io check-rigid-body
```

For source snapshots stored beside jobs, include `rigid_body_state.hpp/.cpp` as
well as the existing `simulation_config` and `simulation_io` files. The makefile
has been updated to compile the new implementation and track its header.

## Validation performed

- Default CPU executable compiles and links.
- Existing configuration/metadata/CSV/restart tests pass.
- New ownership tests check independent copies, resizing/release, constant-force
  integration, and angular-momentum frame conversion.
- Public-interface motion tests check center-of-mass translation, rigid distances,
  and spin angular momentum for freely rotating groups.
- The same motion fixture was run against the base commit and the refactor:
  all 3,600 output lines (positions and linear/angular velocities at 17-digit
  precision) match byte-for-byte over 100 free-motion steps and 100 steps with
  applied monomer forces and torques.

HDF5, MPI, GPU configurations and full contact-collision simulations were not
validated in this step. No remote branch has been pushed.
