# How Ball_group owns and merges particle state {#decco_storage_guide}

A collision starts with two independent aggregates. Collider places both in a common
coordinate system and builds a third Ball_group for the collision. Particle records
can be appended in order. Contact history needs a different treatment because each
entry belongs to **two** particles.

See @ref decco_ball_group for the API. The declarations live in `Collider/ball_group.hpp`,
the forwarding methods in `Collider/ball_group.cpp` and the ownership rules in
`Collider/ball_group_storage.cpp`.

## Choose an operation

@dot
digraph ownership {
  graph [bgcolor="transparent", nodesep=0.24, ranksep=0.36, pad=0.09];
  node [shape=box, style="rounded,filled", fillcolor="#eef5fc", color="#416785", fontname="Helvetica", fontsize=11, margin="0.14,0.08"];
  edge [color="#415975", fontname="Helvetica", fontsize=10, arrowsize=0.62];
  goal [shape=diamond,fillcolor="#fff1ce",label="Combine aggregates?"];
  keep [shape=diamond,fillcolor="#fff1ce",label="Keep using the source?"];
  join [label="Allocate the combined size\nAppend each aggregate"];
  copy [label="Copy physical state\nStart with empty output"];
  move [label="Move ownership\nTransfer pending output"];
  init [label="Initialize the new stage",fillcolor="#dbf1ec"];
  goal -> join [label="yes"];
  goal -> keep [label="no"];
  keep -> copy [label="yes"];
  keep -> move [label="no"];
  join -> init;
}
@enddot

**Copy** when making a symmetric projectile. The two groups can then rotate independently.
Each allocated array, the rigid state and the momentum and energy diagnostics are copied.
The source keeps its legacy writer. The copy has a null `data` pointer, empty `buffers`
and zero `attrs.num_writes`. Copy assignment builds a temporary copy first.

**Move** to hand an existing group to another owner. The destination takes the arrays,
rigid state, diagnostics, legacy writer and buffered output. The source releases its
claim on the arrays and resets its counts. Some configuration remains. Both forms of
self-assignment leave the group alone.

**Finish output before replacing or releasing a group.** Assignment replaces the old
destination state. Ball_group::freeMemory() discards pending buffers, resets sizes
and clears diagnostics. It can be called repeatedly. Destruction releases host resources.
The v2 writer and frame buffer live outside the group and follow the stage I/O lifecycle.
GPU mappings also have their own lifetime. A kernel borrowing `pos` must stop using it
before the owner releases or replaces the allocation.

## Read the storage layout

Let `N = attrs.num_particles` and `P = N*(N-1)/2`. All unordered pairs have slots,
including particles that have never touched. For zero or one particle there are no pair
entries. Doubling a large particle count roughly quadruples pair storage.

Inventory | Length per array | Members
--------- | ---------------- | -------
`particles` | N | `pos`, `vel`, `velh`, `acc`, `w`, `wh`, `aacc`, `R`, `m`, `moi`, `group`
`pairs` | P | `distances`
`wada` particle vectors | N | `nu`, `G`, `E`, `gamma`, `density`, `q`
`wada` pair vectors | P | `a0`, `reducedE`, `reducedG`, `reducedGstar`, `reducedR`, `reducedGamma`
Contact directions | 2P | `wada.n_hats`

Ball_group::allocate_group() checks that twice the pair count fits in a signed
integer, even for a run without JKR. It value-initializes the arrays in a temporary
owner before transferring them. A repeated request of the same size preserves the data.
Release existing storage before changing its size. The count constructor also sets
each radius and mass to one and calculates the corresponding moment of inertia.

Both models keep separation history in `distances`. Linear groups leave all
WadaState vectors empty. The Wada arrays are contiguous and owned by
`Ball_group::wada`. For example, `attrs.interactions.wada.material` selects the
material and `wada.E[i]` holds the resulting Young’s modulus for particle i.
Copying a group duplicates its vectors. Moving the group transfers them.

Ball_group::allocate_group_JKR() requires matching base storage and preserves existing
JKR history on a repeated call. Setting `attrs.interactions.models` alone allocates nothing.

For welded motion, `group[i]` selects a rigid body. The offset `rigid.offset_body[i]`
belongs to particle `i`. The orientation `rigid.q[g]` belongs to body `g`, while
`wada.q[i]` describes an individual JKR particle. Size the rigid vectors and assign dense
group IDs with positive mass in every group before calling Ball_group::init_weld_vectors().

## Trace a two-particle target and a two-particle projectile

Suppose the target lies at x = 0 and 3, and the projectile at x = 6 and 9.
All other coordinates are zero. Each source has a stored separation of 3.
Allocate four particles and call Ball_group::merge_ball_group() twice, target first.

`attrs.num_particles` stays at four. The append cursor `attrs.num_particles_added`
advances from zero to two to four. A group initialized directly through its arrays
can have a zero cursor and still be a valid source. The merge reads the full source
particle count. It checks capacity and required arrays before copying.

For `a > b`, pair `(a,b)` occupies slot `e = a*(a-1)/2 + b`.
There are `a*(a-1)/2` entries in the preceding rows of the lower triangle.

@dot
digraph pair_history {
  graph [bgcolor="transparent", nodesep=0.32, ranksep=0.35, pad=0.09];
  node [shape=box, style="rounded,filled", fillcolor="#eef5fc", color="#416785", fontname="Helvetica", fontsize=11, margin="0.14,0.08"];
  edge [color="#415975", fontname="Helvetica", fontsize=10, arrowsize=0.62];
  start [label="Append source particles at offset k"];
  pair [shape=diamond,fillcolor="#fff1ce",label="Where is the partner?"];
  internal [label="Shift both indices by k\nCopy stored distance and JKR history"];
  cross [label="Measure current separation\nZero new JKR coefficients and normals"];
  end [label="Advance the cursor after all pairs",fillcolor="#dbf1ec"];
  start -> pair;
  pair -> internal [label="same source"];
  pair -> cross [label="earlier aggregate"];
  internal -> end;
  cross -> end;
}
@enddot

Slot | Pair | Distance | Origin
---- | ---- | -------- | ------
0 | (1,0) | 3 | Target slot 0
1 | (2,0) | 6 | New cross pair
2 | (2,1) | 3 | New cross pair
3 | (3,0) | 9 | New cross pair
4 | (3,1) | 6 | New cross pair
5 | (3,2) | 3 | Projectile slot 0

The projectile's particle offset is two, yet its first pair lands in **slot five**.
For JKR, the two body-frame normals at source indices 0 and 1 move to indices
10 and 11 in the destination. Copying the old separation preserves the history
even when the current positions would give a different value.

## Finish the stage before integration

The last append calls `calc_helpfuls(includeRadius)` when the cursor reaches capacity.
Group IDs pass through unchanged. Give unrelated welded bodies distinct IDs before
assembly. The zeros for new cross pairs are temporary values.

In `Collider/aggregate_growth.cpp`, the growth path rebuilds JKR material and reduced
properties when enabled, copies target settings and restores the combined counts.
It then calibrates the timestep, initializes forces and shifts to the origin.
The force initialization establishes the contact state, including NaN normals for
inactive JKR contacts. A raw merge alone does not perform these steps.

## Add a field safely

1. Identify its owner and length. Register an owned raw array in exactly one inventory.
   Register a Wada vector in `particle_fields` or `pair_fields` in
   `Collider/interactions/interaction_state.cpp`. Fields with a different
   extent need explicit sizing, validation and remapping like `n_hats`.
2. Define how an append handles existing history and newly formed pairs. Decide
   whether zero is a valid physical value or just an initialization placeholder.
3. For metadata, inspect attribute assignment and the explicit count and MPI fields
   restored during copy and move. Check cleanup and reuse as well as construction.
4. Check whether restarts, CSV or HDF5 output, MPI exchange or GPU transfers need the field.
5. Extend `VerificationTesting/test_ball_group_storage.cpp`. Cover independent copies,
   moved ownership, repeated growth, allocation guards and a merge with internal pairs
   on both sides. Use distinct history values so recomputation would fail the test.

Run the focused check with `make -C Collider check-ball-group-storage`.
For the wider Collider suite use `bash VerificationTesting/unit_tests.sh collider`.

## Initialize a new interaction state

The functions in `Collider/interactions/interaction_initialization.hpp` separate
fresh particle setup from importing a snapshot and restoring a checkpoint.

@dot
digraph interaction_setup {
  graph [bgcolor="transparent", rankdir=TB, nodesep=0.3, ranksep=0.4];
  node [shape=box, style="rounded,filled", fillcolor="#eef5fc", color="#416785", fontname="Helvetica", fontsize=11];
  edge [color="#415975", fontname="Helvetica", fontsize=10];
  source [shape=diamond, fillcolor="#fff1ce", label="Source of particle state?"];
  generated [label="Initialize material\nSample radii and compute masses"];
  existing [label="Keep radii and masses\nInitialize material"];
  pairs [label="Derive pair properties"];
  forces [label="Position particles and set initial forces"];
  resume [label="Restore saved arrays, contact history\nand random engine state"];
  ready [label="Integrate", fillcolor="#dbf1ec"];
  source -> generated [label="Generated"];
  source -> existing [label="Snapshot or merge"];
  source -> resume [label="V1 or V2 restart"];
  generated -> pairs;
  existing -> pairs;
  pairs -> forces -> ready;
  resume -> ready;
}
@enddot

Use `interactions::initialize_generated()` after base allocation or
`interactions::initialize_existing()` when particle radii and masses are known.
For custom setups, call `initialize_material()` before assigning particle
properties and `initialize_pairs()` afterward. A fresh merged group needs
new pair coefficients even when both source groups were already initialized.
Never call these fresh initialization functions on a resumed checkpoint.

On resume, simulation_restart::resume() calls interactions::allocate_storage()
and reads the saved arrays directly. See @ref restart_interactions for the
record order, version checks and V1 fallback. When adding interaction fields,
update the serializer, compatibility reader and restart fixtures together.

## Evaluate van der Waals attraction on the CPU

For linear contact with `attractionModel = vdw`, use the scalar helpers in
`Collider/interactions/van_der_waals.hpp`. Supply both radii and the effective
surface gap in cm. The force routines return a magnitude in dyn. The caller
applies the direction from particle A toward B and accumulates forces.

- `interactions::vdw::initial_force` preserves the arithmetic used for initial
  forces and peak force estimates during timestep calibration.
- `interactions::vdw::step_force` uses the integration loop's reciprocal
  ordering. Reordering these products can change the last bits of the force.
- `interactions::vdw::potential` returns only the attractive energy in erg.
  The force loops add elastic energy separately.

The force loops enforce the minimum gap. The legacy energy estimators supply
their own gaps. The collapse-speed estimate in `timestep_control.cpp` uses
the minimum separation in the numerator and a varying distance in the
denominator, so it remains separate from the single-gap force routines.

## Evaluate a linear hysteretic contact on the CPU

Initial forces and the typed CPU runner call `pair_interactions::accumulate`
directly. The standalone `contact_forces::accumulate` wrapper also delegates
to this traversal. All three paths use
`interactions::linear_hysteretic` from `Collider/interactions/linear_hysteretic.hpp`.
Call `evaluate` only for a positive overlap and noncoincident centers.
Pass the displacement from A to B and the full-step velocities and spins.

Initialization uses the loading stiffness. Integration calls `step_stiffness`
before updating the stored distance. Decreasing separation selects loading,
and constant or increasing separation selects unloading. When enabled, the caller adds
van der Waals attraction to the returned force on A. In both variants, B
receives the opposite force. Apply each returned torque about its own particle center.

The slip formula retains the original use of A's contact arm for both spin
terms. Rolling resistance contributes an equal and opposite torque pair.
If relative spin is parallel to the contact normal, the rolling direction
has zero length and the rolling torque is zero. The previous CPU loops
divided by zero in this case.

The elastic force magnitude uses half the overlap times the selected stiffness.
The reported pair potential retains the existing convention of half the
stiffness times the squared overlap. The integration loop evaluates this
quantity only on write steps. The model owns no particle or pair storage.

## Evaluate an adhesive contact on the CPU

`initial_forces::init_conditions_JKR` and `Ball_group::sim_one_step_JKR`
call `interactions::wada_contact::evaluate` for each pair. The template argument
`Initial` selects initialization (`true`) or integration (`false`) at compile time.
The caller supplies the packed index, particle data and geometry. The kernel
has no model selector, owns no arrays and performs no pair traversal.

| Header under `Collider/interactions/` | Responsibility |
| --- | --- |
| `jkr_normal.hpp` | Signed separation limit, contact radius, normal force, damping and normal energy |
| `wada_tangential.hpp` | Local directions, sliding and rolling history corrections, incremental twist, torques and tangential energies |
| `wada_contact.hpp` | Decide whether the pair interacts and combine normal and tangential contributions |

Pass the displacement from A to B. The normal points from B to A, so a
positive scalar normal force pushes A away from B. Use CGS units. The caller
applies the returned forces and torques to the two particles, updates distance
history during integration and performs any rank reductions.

### Contact history and phase differences

Initialization creates fresh directions only for positive overlap and clears
the other pairs. During integration, a pair with two stored directions can
remain active across a gap smaller than the JKR separation limit. A larger
gap clears both directions to NaNs. The existing strict comparisons leave
history intact but apply no force at exactly zero overlap or exactly the
separation limit. A previously detached pair must overlap to make contact.

The two phases retain different damping ratios and arithmetic order. Sliding
is evaluated before rolling because the sliding correction can change the
directions used for rolling. Both corrections write back to the existing
body-frame slots. Twisting uses only the current integration increment.
Recorded energy is accumulated in sliding, rolling, twisting (integration
only), then normal order. Resume reads the saved directions directly.
Reinitializing them on resume would discard the contact history.

## Traverse CPU particle pairs

See @ref decco_interaction_guide for a worked example with two MPI ranks
and two OpenMP threads per rank.

`Collider/interactions/pair_interactions.hpp` supplies one packed traversal
for the linear and Wada CPU paths. The contact model, attraction and initialization
phase are C++17 template arguments. The visitor is a concrete callable.
There is no runtime model lookup inside the traversal.

The packed slot for particle indices `a > b` is `e = a*(a-1)/2 + b`.
Rank `r` of `P` visits slots `r, r+P, r+2P, ...`. Each worker gets a
contiguous block of this rank's sequence. Blocks differ by at most one pair.
An integer binary search locates the first row of each nonempty block.
The next row starts exactly `a` slots later. Advancing by these boundaries
avoids solving a quadratic for each pair and requires no stored pair list.
The total number of candidate pairs remains `N*(N-1)/2`.

| CPU operation | Traversal and history |
| --- | --- |
| Linear initialization | All pairs on each rank, loading stiffness, initialize distances |
| Wada initialization | All pairs on each rank, initialize directions, leave distances untouched |
| Linear integration | Rank-strided slots split across the actual OpenMP team, update distances |
| Wada integration | Serial within each rank, update directions and distances for owned slots |

Both linear paths skip pairs in the same welded group before touching
history. Wada receives separated pairs too, since a previous bond may
persist or break. Keep writes to accelerations and potential energy in
`pair_interactions::Output` so the OpenMP reduction uses private storage.
The caller still owns MPI reductions, rigid-group reduction and integration.
The GPU force loop is separate.
