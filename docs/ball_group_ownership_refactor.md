# Ball_group ownership, copying, merging, and cleanup

Base: master `4a0300d` (pushed unused-code audit).

Step 5 of the agreed plan. Host lifetime operations now live in
`Collider/ball_group_storage.cpp`; the public pointer-based kernel interface is
retained. This change fixes ownership and storage errors, rather than being a
behavior-neutral extraction.

## Findings and changes

| Previous behavior | New behavior |
| --- | --- |
| Assignment aliased host arrays and the output writer, losing the destination's old allocations. | Copy assignment makes independent host arrays; move assignment releases the old state and transfers ownership. |
| The copy constructor deep-copied arrays but shared the writer, and used shallow temporary assignment to allocate. | Copies allocate directly, copy rigid state independently, and detach output. |
| No destructor released temporary projectiles, loaded collision inputs, or replaced growth stages. | Destruction releases all owned host arrays and the writer. |
| `freeMemory()` left dangling pointers and checked the mutable JKR flag before releasing JKR arrays. | Cleanup follows pointers, clears them, releases buffers/rigid state, resets storage counts, and is repeatable. |
| Merge copied `num_particles` entries from pair-distance storage, even for a one-particle source with zero pairs. | Internal pairs are remapped with the triangular pair index; new cross-pair distances are computed from geometry. |
| JKR merge copied only material arrays. | Particle orientations and internal pair/contact data are also copied with the proper indices. |
| Allocation caught errors and continued with partial storage; scalar arrays/group IDs were uninitialized. | Allocations are staged and value-initialized; failures propagate without installing partial storage. |
| The count constructor allocated JKR arrays without setting `attrs.JKR`. | Successful JKR allocation sets the flag; repeat allocation at the same size preserves existing arrays. |
| Growth overwrote the new merge cursor with the target's cursor. | Growth explicitly retains the new pair count and completed merge cursor after configuration transfer. |

An unconfigured radius distribution and material now have defined defaults to
avoid reading indeterminate enum values during copy/move. Configured input still
overrides these defaults. Weld allocation uses the declared group count rather
than examining uninitialized group IDs; subsequent loading/initialization sets
actual memberships.

## Ownership contract

Each Ball_group owns its host arrays and `data`. Public array pointers are for
existing kernel access, not for rebinding to external/borrowed memory. Copies
preserve physical state and configuration (including particle/pair counts and MPI
rank/size), but have `data == nullptr`, empty output buffers, and `num_writes == 0`.
A copied aggregate needs `init_data()`/`sim_init_write()` before recording. This is
particularly important for symmetric BCCA projectiles: destroying a projectile
must not destroy the target's writer.

Moves transfer arrays, rigid state, writer, and pending buffers. The source is
left empty and can be destroyed, explicitly cleaned, assigned, or allocated again.
Self-copy and self-move assignment are no-ops. Moves are not declared `noexcept`
because copying configuration strings can allocate. The legacy attributes-only
assignment still omits `num_pairs` and MPI rank/size; full Ball_group operations
handle those fields explicitly. String assignments precede count mutations, so a
string-allocation failure cannot leave old storage with replacement counts.

`freeMemory()` retains input configuration, releases storage, and resets particle,
pair, group, merge, and pending-write counts. It does not flush pending output.
Normal simulation recording remains responsible for writes. Default, count, and
file-based constructors support cleanup on exceptions, including partially
allocated/copied states.

A second base allocation with a different size is rejected; explicitly release
storage first or assign a newly constructed group. Negative counts and pair counts
that exceed the current signed-int indexing capacity are rejected before allocation.

## Merge contract

The destination must have enough allocated capacity; the merge cursor is
`attrs.num_particles_added`. Validation occurs before any array is modified.
Invalid capacity, self-merge, inconsistent pair counts, or missing JKR storage
throw standard exceptions. An empty source is a no-op.

Particle ordering, caller-supplied group IDs, and `includeRadius` are retained.
Merge does not share source arrays, writer, buffers, or rigid-state vectors.
Existing callers rebuild welded state and initial forces after merging. JKR
cross-pair material coefficients are zero placeholders until `JKRreducedInit()`;
contact normals start at zero. Internal JKR history is copied, although the
existing force-initialization workflow may subsequently reinitialize it. This
patch does not change JKR force laws or establish new restart/contact-history
semantics.

## Remaining boundaries

GPU mappings/device allocations still belong to the existing GPU execution path.
Copying/moving/freeing host state during active GPU execution is unsupported; this
patch does not redesign or validate device lifetime. MPI and HDF5 execution are
also not verified here. Existing code outside this repository that relied on
shallow Ball_group assignment must use explicit references for shared access.

The later-stage welded BCCA group-label policy is separate: projectile creation
assigns every projectile particle one new group ID while inheriting the copied
aggregate's group count. A multi-group projectile can therefore advertise unused
groups. This patch preserves that policy; the growth fixture covers repeated
non-welded appends and one welded append from a single-group seed.

No unused functions are removed as a follow-up to the marking-only audit.

## Regression coverage and local validation

`VerificationTesting/test_ball_group_storage.cpp` checks:

- Copy construction/assignment, size/model changes, independent physical/rigid/JKR
  state, self-assignment, writer detachment, and source-first cleanup.
- Move construction/assignment, writer/buffer transfer, empty assignment,
  repeated cleanup, reuse, and scope-based destruction.
- One-/two-particle merges, nonzero triangular pair offsets, group IDs,
  material/contact/orientation copying, and source lifetime independence.
- Rejected invalid allocations and merges, zero-size storage, repeated JKR
  allocation, and cleanup after a configuration-flag change.
- The production `target = target.add_projectile(BCCA)` expression across
  two non-welded stages and one welded stage, without running timesteps.

The new check is included in `VerificationTesting/unit_tests.sh`.

```bash
# Focused runtime checks:
make -C Collider check-ball-group-storage
# Existing unit/regression suite:
bash VerificationTesting/unit_tests.sh

# Separate sanitizer build; does not reuse ordinary object files:
make -C Collider -j2 OBJDIR=objs_ownership_san \
  CXXFLAGS='-g -O0 -std=c++17 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer -fno-elide-constructors' \
  objs_ownership_san/ball_group_storage_test
ASAN_OPTIONS=detect_leaks=1 make -C Collider OBJDIR=objs_ownership_san \
  CXXFLAGS='-g -O0 -std=c++17 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer -fno-elide-constructors' \
  check-ball-group-storage
```

Preparation validation: CPU executable, focused/regression test binaries, and the
ASan/UBSan ownership binary (with copy elision disabled) compiled. The ownership
inventory was checked against all 25 declared host array pointers. Shell syntax,
whitespace, and clean-base patch applicability were checked.
Unit tests, sanitizer executables, and physics simulations were not run, following
the existing local-testing workflow. Runtime correctness remains to be checked
with the commands above. MPI/GPU/HDF5 builds were not compiled.
