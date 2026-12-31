# How Collider selects and runs particle interactions {#decco_interaction_guide}

A simulation selects one contact law and one additional attraction law.
A growth run can change its particle count, timestep and contact history
many times while keeping that selection. The CPU workflow makes the choice
once at job entry and passes it through the stage loop as a C++ type.

To trace a run, start with the question that matches the behavior you see.

| Question | First place to look under `Collider/` |
| --- | --- |
| Why did this job select or reject a model? | `simulation_config.cpp`, then `interactions/interaction_validation.cpp` |
| Where does a selection become executable code? | `simulation_workflow.cpp` and `interactions/interaction_dispatch.hpp` |
| Why does a fresh stage start with these accelerations? | `initial_forces.cpp` and `aggregate_growth.cpp` |
| Which particles interact on this step? | `interactions/pair_interactions.hpp` |
| Where does the pair contribution go? | `simulation_runner.cpp` for linear contact, `ball_group.cpp` for Wada |
| Why did a resumed contact retain its previous state? | `simulation_restart.cpp` and `interactions/interaction_restart.hpp` |

See @ref decco_interactions for the API and @ref decco_configuration_defaults
for the input keys, units and supported combinations.
See @ref decco_force_math for the equations and recorded energy conventions.
To implement a new law, follow @ref decco_add_interaction.

## From two input keys to one CPU workflow

`simulation_config::parse_input_file` resolves the job settings.
`Ball_group_attributes::interactions` holds the resulting
`InteractionParameters`. Its `models` member stores the two enums.
`InteractionModels::capabilities()` describes storage, welding and GPU
support. `validate_settings` checks the execution target and scalar settings.
`validate_storage` checks allocated extents. `validate_stage` also checks
the calibrated linear stiffnesses when validating a prepared stage.

| contactModel | attractionModel | Type in `interactions` | Physical meaning |
| --- | --- | --- | --- |
| `linearHysteretic` | `vdw` | `LinearVdw` | Linear contact plus surface attraction, including across a gap |
| `linearHysteretic` | `none` | `LinearNone` | Dry contact with sliding and rolling resistance |
| `wada` | `none` | `Wada` | Intrinsic JKR adhesion with Wada tangential mechanics |

**The meaning of `none` depends on the contact law.** It disables the
additional attraction. An existing Wada contact can still transmit force
across a gap. Wada with additional vdW is rejected.

@dot
digraph cpu_dispatch {
  graph [bgcolor="transparent", nodesep=0.25, ranksep=0.38, pad=0.1];
  node [shape=box, style="rounded,filled", fillcolor="#eef5fc", color="#416785", fontname="Helvetica", fontsize=11, margin="0.14,0.08"];
  edge [color="#415975", fontname="Helvetica", fontsize=10, arrowsize=0.65];
  job [label="Parsed job"];
  dispatch [label="simulation_workflow::run\ninteractions::dispatch", fillcolor="#fff1ce"];
  selected [label="run_job<Physics>\nLinearVdw, LinearNone or Wada"];
  legacy [label="Legacy workflow\nrun_legacy"];
  modern [label="v2 workflow\nsimulation_io::run_stage"];
  loop [label="integrate_impl<Contact, Attraction>\nOne loop per trajectory", fillcolor="#dbf1ec"];
  spring [label="linear_step<Attraction>"];
  adhesive [label="Ball_group::sim_one_step_JKR"];
  job -> dispatch -> selected;
  selected -> legacy [label="legacy"];
  selected -> modern [label="v2"];
  legacy -> loop [label="simulation_runner::run"];
  modern -> loop [label="simulation_runner::run_v2"];
  loop -> spring [label="linear"];
  loop -> adhesive [label="Wada"];
}
@enddot

`interactions::dispatch` validates the selection and invokes the workflow
with an empty `Physics` tag. Its `contact` and `attraction` members are
compile-time constants. The tag carries no coefficients or particle arrays.
The arrows leaving `integrate_impl` represent alternatives resolved by
`if constexpr`. Only the selected step implementation runs in that loop.

The typed overloads keep the choice through `append_projectile`, retries
and v2 continuation. A legacy reload checks the newly read model pair against
the selected type. A v2 checkpoint checks the saved selection before restoring
model-specific records. Setup, calibration and serialization can still inspect
the settings. Standalone calls without a tag, including direct calls from
tests, select their own implementation.

## What belongs to a stage

| Owner | Contents | When they change |
| --- | --- | --- |
| `attrs.interactions` | Model pair, material selection, friction, restitution, stiffnesses and vdW parameters | Parsing, calibration or checkpoint restore |
| `Ball_group` | Particle arrays, group IDs and one distance per unordered pair | Allocation, merge, motion and pair traversal |
| `Ball_group::wada` | Material arrays, orientations, reduced pair properties and two body-frame directions per pair | Wada setup, motion, contact evolution or restore |
| `Ball_group::rigid` | Body centers, orientations, inertia and particle offsets | Welded initialization and rigid motion |
| `pair_interactions::Output` | Borrowed acceleration arrays and a reference to potential energy | Bound to the current accumulation destinations |

Linear groups leave Wada vectors empty. Both linear variants keep pair
distances. Even a dry pair that separates must update its distance so the
next approach can select the loading branch. Changing an enum on a populated
group does not rebuild its storage. See @ref decco_storage_guide for copy,
move, merge and allocation rules.

### Fresh stage or continuation?

- **Generated particles.** Initialize material before calculating masses.
  Derive pair properties after assigning radii.
- **Imported particles.** A trajectory supplies geometry and motion for a
  new calculation. `initialize_existing` retains the supplied radii and
  masses. After placement, compute the new stage's initial forces.
- **Growth.** `aggregate_growth::append_projectile` merges the target and
  projectile, inherits the target settings, derives pair properties for the
  combined group, calibrates the timestep and evaluates initial forces.
- **Interrupted v2 stage.** `simulation_restart::resume` restores the saved
  arrays, integration clock, calibrated coefficients and random engine.
  Repeating fresh force initialization would change contact history.
  A continuation starts at the next integration step after the committed save.

The trajectory schema, checkpoint header version and interaction record
version are independent. `simulation_restart.cpp` owns the complete stage
archive. `interaction_restart.hpp` defines the interaction records within it.
A V1 checkpoint with the old JKR flag clear maps to linear contact with vdW.
It cannot identify dry linear contact. See @ref restart_interactions for the
compatibility rules and @ref decco_data_guide for the output lifecycle.

## Follow one integration step

See @ref decco_integration_guide for the array values at each half kick
and @ref decco_schedule for the last update and recorded timestamp.

@dot
digraph cpu_step {
  graph [bgcolor="transparent", nodesep=0.23, ranksep=0.35, pad=0.1];
  node [shape=box, style="rounded,filled", fillcolor="#eef5fc", color="#416785", fontname="Helvetica", fontsize=11, margin="0.14,0.08"];
  edge [color="#415975", fontname="Helvetica", fontsize=10, arrowsize=0.65];
  predict [label="Advance to half-step velocities\nUpdate geometry and clear accelerations"];
  traverse [label="Visit owned packed slots"];
  linear [label="Linear contact\nOptional vdW"];
  wada [label="Wada contact lifetime\nJKR and tangential response"];
  sum [label="Accumulate particle contributions\nCombine thread and rank results", fillcolor="#fff1ce"];
  rigid [label="Reduce particle loads to bodies"];
  finish [label="Complete velocities and spins", fillcolor="#dbf1ec"];
  save [label="Record frame if requested"];
  predict -> traverse;
  traverse -> linear;
  traverse -> wada;
  linear -> sum;
  wada -> sum;
  sum -> rigid [label="welded"];
  sum -> finish [label="free particles"];
  rigid -> finish;
  finish -> save;
}
@enddot

The linear CPU path calls `half_step_updates` before visiting pairs.
The Wada path also advances each orientation using the half-step spin.
Pair geometry uses the advanced positions [cm]. Contact routines receive
the full-step velocity [cm/s] and spin [rad/s] arrays. The distinction
matters when tracing a friction or damping difference.

`pair_interactions::accumulate` supplies destinations to `apply`.
For a force [dyn] or torque [dyn cm], `apply` divides by the receiving
particle's mass [g] or moment of inertia [g cm²] before accumulating.
It adds potential energy [erg] when recording is requested. A step without
output must still advance the contact history.

| Pair path | Relevant headers under `Collider/interactions/` | Decision made for this pair |
| --- | --- | --- |
| Linear | `linear_hysteretic.hpp` | For positive overlap, use loading stiffness initially or when approaching. Equal or increasing distance selects unloading during integration. |
| Additional vdW | `van_der_waals.hpp` | Use the effective gap for attraction and recorded energy. The dry specialization omits this calculation. |
| Wada | `wada_contact.hpp` | Decide whether to create, preserve or break the contact before applying the response. |
| Active Wada contact | `jkr_normal.hpp`, `wada_tangential.hpp` | Combine normal adhesion with sliding, rolling and twisting contributions. |

For welded groups, pairs inside a body return before updating history.
After particle accumulation, `group_accs_from_monomer` reduces the loads
to the rigid bodies. The runner finishes the velocity update before
`simulation_io::record_frame` handles a requested save. A saved frame
index and an integration step number can differ.

## Worked example of pair ownership

For zero-based indices `a > b`, slot `e = a*(a-1)/2 + b` stores that
unordered pair. Five particles give ten slots. With two ranks and two
OpenMP threads per rank, the linear integration loop divides them as follows.

| Rank | Thread | Slots | Particle pairs (a, b) |
| --- | --- | --- | --- |
| 0 | 0 | 0, 2, 4 | (1, 0), (2, 1), (3, 1) |
| 0 | 1 | 6, 8 | (4, 0), (4, 2) |
| 1 | 0 | 1, 3, 5 | (2, 0), (3, 0), (3, 2) |
| 1 | 1 | 7, 9 | (4, 1), (4, 3) |

For example, slot 7 belongs to rank 1 because `7 % 2 = 1`. It begins
that rank's second block. A binary search finds row 4, which starts at
slot 6. Subtraction gives partner 1. The thread advances by the rank
count to slot 9 and reuses row 4. Each nonempty block performs one row
search. No explicit pair list is stored.

One worker owns a slot, but many slots can contribute to the same particle.
Linear OpenMP accumulation uses private reduction arrays for both
accelerations and a scalar reduction for energy. Wada visits its rank's
slots serially. Initial force evaluation visits all pairs on every rank.

In MPI builds all ranks participate in the acceleration all-reductions.
Only rank zero receives the reduced potential energy. Other ranks can hold
stale copies of pair history. Before checkpoint publication, `gather_pairs`
combines the owning rank's distance and, for Wada, its two directions.
A bitwise reduction with zero from nonowners preserves signed zeros and
inactive NaN representations.

## Execution boundaries and checks

The production entry point in `Collider.cpp` still exits when compiled
with `MPI_ENABLE`. The verification probe initializes MPI independently
and exercises the stage runner. The OpenACC implementation uses a separate
loop in `ball_group.cpp` for unwelded linear particles with vdW and legacy
output. CPU traversal changes do not propagate to that loop automatically.

| What to check | Command from the repository root |
| --- | --- |
| Setup, ownership and CPU stepping | `bash VerificationTesting/unit_tests.sh collider` |
| Stage continuation and checkpoint compatibility | `bash VerificationTesting/unit_tests.sh data` |
| Serial and OpenMP consistency | `python3 VerificationTesting/verify_interactions.py` |
| MPI or NVIDIA execution on equipped hosts | Add `--mpi` or `--gpu` to the preceding command |
| Available full regression attempts | `python3 VerificationTesting/full_regression.py --list` |

See `VerificationTesting/README_verification_jobs.md` for baseline selection,
the full comparison procedure and the scope of the integration benchmarks.
