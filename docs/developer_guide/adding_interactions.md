# Adding a contact or attraction model {#decco_add_interaction}

Start by writing down one allowed pair of input strings and one pair that
must fail. Follow the allowed pair from parsing through a fresh step, a
growth stage and a resumed step. Each must run the same physics. The
unsupported pair should fail before a simulation starts.

Use @ref decco_interaction_guide for the call sequence and
@ref decco_force_math for force signs, units and existing energy conventions.
Paths below are relative to `Collider/` unless they begin with another
repository directory.

## 1. Decide what changes

| Proposed change | Start here | What to preserve |
| --- | --- | --- |
| Another material with the same equations | Material selection in `simulation_config.cpp` and properties in `jkr_initialization.cpp` | Existing dispatch tags. Check material validation and restart identifiers. |
| An additional force across a gap | `AttractionModel` and the linear branch of `interactions/pair_interactions.hpp` | The underlying contact's loading and friction rules unless the model explicitly changes them |
| A different contact response or bond lifetime | `ContactModel` and a new contact kernel under `interactions/` | Shared traversal, pair indexing and caller-owned reductions |
| A new compatible combination of existing laws | `InteractionModels::capabilities()` and `interactions::dispatch` | One specialization per supported pair, including correct initialization and restart |

For each allowed combination, specify its parameters in CGS, required
history, valid separations, energy definition, timestep criterion and
support for welding and each backend. Decide whether a separated pair can
interact and whether a previous contact changes that answer. For example,
Wada with `none` can retain an adhesive bond. Enabling Wada with another
attraction would also require revisiting the compile-time restriction in
`pair_interactions::apply` and the Wada step itself. That combination
remains unsupported.

### Worked example throughout this guide

Suppose a proposed `linearHysteretic` + `finiteRange` law adds a short-range
attraction without adding history. Use CPU, free particles only, and reject
positive `eta` until its setup energy is defined. These are illustrative
design choices. **The shipped parser does not accept `finiteRange`.**

Let `g = d - rA - rB` be the signed surface gap in cm, `L > 0` the range
in cm and `F0 > 0` the peak force in dyn. For distinct centers, add the
following magnitude along the unit vector from A to B. Choose zero
potential outside the range.

| Gap | Magnitude on A toward B | Additional potential in erg |
| --- | --- | --- |
| `g <= 0` | `F0` | `F0 * (g - L/2)` |
| `0 < g < L` | `F0 * (1 - g/L)` | `-F0 * (L - g)^2 / (2*L)` |
| `g >= L` | `0` | `0` |

This gives a small independent test before integrating a trajectory.
At half range expect `F0/2` and `-F0*L/8`. At touching expect `F0` and
`-F0*L/2`. Both quantities are continuous at both boundaries. Differentiating
the potential with respect to the gap gives the attractive magnitude.
At overlap, add the contact contribution separately. For a unit test,
subtract the dry result at identical geometry, history and stiffness to
isolate this attraction.

## 2. Register the pair and reject invalid inputs

1. In `interactions/interaction_models.hpp`, extend the appropriate enum,
   add a named `inline constexpr InteractionModels` pair and make
   `capabilities()` explicitly accept only implemented combinations.
   The flags currently describe Wada storage, welded support and GPU
   support. Give new history its own storage rule.
2. Put scalar inputs and calibrated values in
   `interactions/interaction_parameters.hpp`. Extend `parse_models` and
   `parse_interactions` in `simulation_config.cpp`. Convert units once,
   document scaling, update error messages and preserve existing defaults.
   Check `default_files/default_input.json`, relevant `makeSims/` generators,
   `VerificationTesting/verification_jobs.py` and the comparison scripts.
3. In `interactions/interaction_validation.cpp`, check backend and welding
   in `validate_execution`, input domains in `validate_settings`, array
   extents in `validate_storage` and calibrated values in `validate_stage`.
   Reject nonfinite inputs. Make errors name the selected law and bad key.
4. Audit conditions that equate every non-dry selection with vdW. For the
   example, require positive finite `F0` and `L`, avoid reading unused `Ha`
   and `h_min`, and reject positive `eta` in both validation and the direct
   speed calculation. Preserve the Wada collapse estimate.

To find assumptions beyond the parser, run these searches at the repository root.

```bash
git grep -nE 'uses_wada\(|dry_linear\(|wada_state|AttractionModel::' -- Collider
git grep -nE 'LinearVdw|LinearNone|Physics::|interactions::dispatch' -- Collider
git grep -nE 'contactModel|attractionModel' -- default_files makeSims VerificationTesting
```

## 3. Carry the choice through the whole job

`simulation_workflow::run` dispatches at job entry. Keep the selected type
through retries, growth and both output schemas. Use compile-time branches
inside typed code. Keep model selection, virtual calls and function-pointer
lookups out of the trajectory, step and pair loops.

In `interactions/interaction_dispatch.hpp`, add a `Physics<...>` alias for
the named pair and match both enums in `dispatch`. A generic workflow must
compile for every tag and return a common type. The current final return
selects `LinearVdw` for every validated pair left over. Make that match
explicit and reject unhandled selections when extending the set. Otherwise
a newly validated law can silently execute the old force kernel.

### A dispatch check you can compile today

This test exercises the current tags. Add the proposed named pair to the
loop after registering it. A fallback to another tag then fails the equality
checks. Save the block as `check_dispatch.cpp` in a temporary directory.

```cpp
#include "interactions/interaction_dispatch.hpp"
#include <cassert>
#include <initializer_list>

int main()
{
    using namespace interactions;
    for (auto requested : {linear_vdw, linear_none, wada}) {
        int calls = 0;
        dispatch(requested, [&](auto tag) {
            using P = decltype(tag);
            ++calls;
            assert(P::contact == requested.contact_model);
            assert(P::attraction == requested.attraction_model);
            P::check_input(requested);
        });
        assert(calls == 1);
    }

    bool rejected = false;
    try {
        dispatch({ContactModel::Wada, AttractionModel::VanDerWaals},
                 [](auto) { assert(false); });
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    assert(rejected);
}
```

From the repository root, with `tmp` set to that directory, run

```bash
g++ -std=c++17 -I Collider "$tmp/check_dispatch.cpp" -o "$tmp/check_dispatch"
"$tmp/check_dispatch"
```

This checks one invocation per call to `dispatch`. To check the job
boundary, set a breakpoint at the dispatch call in `simulation_workflow::run`
and run a multi-stage job. Expect one hit for that job, including retries.
Keep `Physics::check_input` on legacy reloads.

### Link every supported entry point

The typed definitions below live in source files. Follow an existing tag
through the explicit instantiations at the ends of those files. A header-only
dispatch test can pass even when the full program fails to link.

| Source file | What to add or inspect |
| --- | --- |
| `simulation_runner.cpp` | Instantiate `run` and `run_v2` for the tag. Check `integrate_impl`. It currently routes every non-Wada model to `linear_step<Attraction>`. |
| `simulation_io.cpp` | Instantiate `run_stage` and check fresh and resumed v2 stages. |
| `aggregate_growth.cpp` | Instantiate `append_projectile`. Its non-Wada branch calls the typed linear initializer directly. |
| `initial_forces.cpp` | Instantiate `init_conditions<Attraction>` for a new linear attraction. A new contact needs its own initial response. |

For `finiteRange`, the contact is still linear, so the attraction template
can travel through the existing linear step. A third contact model needs
an explicit route at every Wada-versus-linear branch. Review standalone
`simulation_runner::step`, `contact_forces::accumulate` and untyped
initializers too. Make each support the new selection or reject it clearly.

## 4. Implement the force and its initialization

Put the model equations in a small header under `interactions/`. Pass
geometry, coefficients and any required state explicitly. If the model
needs a new translation unit, add it to the build in `makefile`. Keep
`pair_interactions::for_each` responsible for indexing and
`pair_interactions::accumulate` responsible for local accumulation.

- **Geometry.** `ab` points from A to B. Positive overlap means compression.
  Specify behavior at exact contact, at cutoff, on separation and on
  recontact. Guard undefined normalizations. Skip intra-body pairs before
  modifying history when supporting welding.
- **Output.** Supply forces in dyn and torques about each particle center
  in dyn cm. Apply opposite translational forces and divide by each mass
  and moment of inertia once. Write through `pair_interactions::Output`
  so the OpenMP reduction receives contributions. Avoid shared scratch
  arrays and writes to another pair's history.
- **History.** Advance it on every applicable step, including steps with
  `record == false`. Gate the diagnostic energy in erg on `record`.
  Initialization uses the full pair set on every rank. Integration
  partitions by rank and splits the linear path across the OpenMP team.
- **Phase.** Check both `Initial` specializations. A fresh configuration
  must start with the new forces. Restart must retain the saved forces
  and history. A step-zero output is a useful separate assertion.

For `finiteRange`, inspect all three attraction decisions in `apply`.
The current non-vdW path returns early for separated particles, the
overlap path assumes a non-`none` energy comes from vdW, and the separated
energy branch specifically tests for vdW. A change only to the force
expression misses the half-range test. Even beyond the cutoff, update
the previous distance so recontact selects the correct spring branch.

### Calibration and setup energy

Update `timestep_control.cpp`, `potential_energy.cpp` and
`collision_setup.cpp` together. Name the fastest timescale and justify
how the integration step resolves it. Define the stationary limit, any
collapse-speed estimate and the energy used to choose an impact speed.
Review the assumptions about zero acceleration and collapse speed in
`simulation_config.cpp`.

For the example, the slope magnitude inside the range is `F0/L` in
dyn/cm. Include that scale in a timestep study. Test particles starting
at rest both inside and outside the range. A distant pair can have exactly
zero acceleration. The existing vdW fall calculation would describe a
different trajectory. Verify convergence by reducing the step at fixed
physical parameters.

## 5. Preserve state through growth and restart

A memoryless attraction like the example needs its parameters saved and
still uses the linear pair distances. It needs no new per-pair vector.
For a history-dependent law, specify the owner and lifetime of each value
before allocating memory.

| Lifetime | Implementation and test |
| --- | --- |
| Job or calibrated stage | Keep scalar values in `InteractionParameters`. Check parse, copy, calibration and restore. |
| Particle | Follow `interaction_state.hpp` and `interaction_state.cpp` under `interactions/`. Allocate only for models that need it. Check `N` entries and imported particle properties. |
| Unordered pair | For `a > b`, use `e = a*(a-1)/2 + b` and `N*(N-1)/2` slots. Use the existing widened index helpers. Check empty and one-particle groups. |
| Temporary calculation | Keep local to the invocation or worker. Recompute derived values only when doing so preserves restart behavior. |

Wire storage into `ball_group.hpp`, `ball_group_storage.cpp` and
`interactions/interaction_initialization.cpp`. Test deep copy, move,
release, repeated allocation and merge. A generated group needs material
before mass calculation. An imported group keeps its radii and masses.
Derive pair properties after radii are available. See @ref decco_storage_guide.

**Merge check.** Append two particles to a three-particle target. The
projectile's pair `(1,0)` becomes `(4,3)`, moving from slot 0 to slot 9.
The target keeps slots 0–2. The six cross pairs occupy slots 3–5 and 6–8.
Give the two original slot-zero records different sentinel values and
check them immediately after remapping, before any fresh force evaluation.

### Checkpoint compatibility

1. Add stable model names in `interactions/interaction_restart.hpp`.
   Check the saved pair before interpreting its records. Extend
   `parameters`, `particle` or `pair` as required. A changed history
   layout needs a new interaction version and a reader for old records
   or a clear rejection. Preserve the meaning of existing records.
2. Update the matching calls in `simulation_restart.cpp`. The outer
   checkpoint version, interaction record version and trajectory schema
   are separate. The V1 JKR flag cannot encode a new law. Preserve the
   existing legacy mappings and reject incompatible requests.
3. For distributed mutable history, update `gather_pairs`. Rank
   `e % ranks` owns slot `e`. The existing packing width is one double
   for distance or seven for distance plus two Wada directions. Update
   width, packing and unpacking together. Preserve signed zeros and
   inactive NaN bits when collecting history.
4. Compare an uninterrupted run with a run resumed from a committed
   frame. Check the first resumed step, internal history, forces and final
   state. Include a mismatch test and an older checkpoint. See
   @ref restart_interactions for existing compatibility rules.

## 6. Prove the model is being exercised

Add tests with independent expected values before using a simulation
as a baseline. Agreement between serial and parallel runs alone can miss
a shared selection error.

| Test | Evidence to collect |
| --- | --- |
| Input and dispatch | Allowed and rejected combinations, invalid coefficients, correct tag, conflicting reload and unsupported backends |
| Pair kernel | An analytic force and energy at each boundary, a nonzero torque case where applicable, unequal radii and a separated pair |
| Stage | Step-zero acceleration, one integration step, identical history across recording cadences, a growth merge and a restart |
| Parallel execution | Coverage of owned slots, per-particle loads and energy against serial with stated tolerances. Include more ranks than pairs. |
| Existing physics | Unchanged results for all previously supported combinations with matching inputs. Compare performance at fixed workload and thread count. |

In `VerificationTesting/interaction_probe.cpp`, extend `check_support`,
the partition evaluator, fixture setup and the calls to `simulate`.
Keep expected support independent of the production capability function.
Add the same case names to `CASES` in `VerificationTesting/verify_interactions.py`
and check backend-specific case filters. A passing report must actually
list the new case on each supported backend.

Run the relevant suites from the repository root after implementing a law.

```bash
bash VerificationTesting/unit_tests.sh collider
bash VerificationTesting/unit_tests.sh data
bash VerificationTesting/unit_tests.sh python
python3 VerificationTesting/verify_interactions.py -j 4
```

Here `-j 4` controls compilation. Add `--mpi` or `--gpu` on equipped
hosts. The MPI probe exercises the stage runner separately from the
production entry point. The OpenACC loop in `ball_group.cpp` is separate
from CPU traversal. Keep GPU support disabled for a new pair until its
device parameters, kernels and output path are implemented and tested.

For longer comparisons, follow `VerificationTesting/README_verification_jobs.md`.
Preserve old baselines. Give new physics a separate reference after
checking the analytic cases and timestep convergence. Document the new
input keys, compatibility matrix, equations, energy conventions and
restart behavior alongside the implementation.
