# Ball_group usage audit — annotations only

Base: master `41a1efa` (constructor dispatch extraction).

This is the marking-only version of step 4 in the agreed refactor plan. No
functions, declarations, fields, old implementations, or experimental snippets
have been deleted, disabled, renamed, or moved. No deprecation attributes or new
compiler warnings have been introduced. Every source-file change adds comments.

The findings describe this repository snapshot, not the author's intent. In
particular, **no callers found does not mean obsolete or safe to remove**. Some
entries may be public utilities, planned features, or work in progress.

## Scope and method

The review covers the Ball_group API, its implementations and forwarding methods,
the related free functions declared in `ball_group.hpp`, major commented-out
implementation blocks in `ball_group.cpp`, and the extracted implementations
needed to trace those methods.

References were searched across tracked C/C++ sources and headers outside
`archive/`, `archiveColliders/`, and `external/`, including the current Collider,
utilities, data, timing, and verification sources. Comments and string literals
were excluded when identifying executable references. Definitions, declarations,
facade forwarding calls, and actual callers were distinguished by inspection.
Identifier references were also checked, rather than searching only call syntax.
Test references were recorded separately. Conditional source was retained in the
search: lack of use in the default CPU build alone is not evidence of disuse.

Archive matches were checked separately for the older helper names. For example,
`spawn_particles`, `calc_mass`, `calc_VDW_force_mag`, `get_soc`, `parseSimData`, and
the old sphere-generation names appear in archived sources. Those matches do not
establish use by the current Collider. Archives were not modified.

This is a source-reference audit, not a compiler-derived whole-program call graph.
It cannot rule out external callers, other branches, generated callers, or future
work. It is not an exhaustive unused-variable/include/attribute audit, and it does
not label every commented debug line. Line numbers are intentionally omitted;
the `AUDIT[...]` markers and function names remain searchable after later edits.

## Marker meanings

| Marker | Meaning |
| --- | --- |
| `AUDIT[no-callers]` | No executable callers found outside the helper's own forwarding chain. For fields, no references beyond their initializers were found. |
| `AUDIT[declaration-only]` | A declaration remains, but no active matching implementation or call was found in the current source tree. |
| `AUDIT[test-only]` | Tests call this helper, but no simulation-workflow caller was found. Keep the tests and helper. |
| `AUDIT[compatibility]` | The facade is unused by the current workflow or used only by tests; its underlying implementation remains active. |
| `AUDIT[commented-out]` | The marked code is already a comment. It may be historical or in progress. |
| `AUDIT[conditional]` | Optional backend/format or runtime-selected code; explicitly not classified as unused. |

## Implemented helpers with no callers found

| Entry | Evidence and location |
| --- | --- |
| `Ball_group::calc_VDW_force_mag()` | Declaration and definition only in current executable source. Commented force-scaling expressions refer to it. |
| `Ball_group::calc_mass()` | Declaration and definition only. Other mass formulas remain active elsewhere; this finding concerns this method specifically. |
| `Ball_group::get_soc()` | Declaration and definition only. The `attrs.soc` field itself is actively used. |
| `Ball_group::spawn_particles()` | Declaration and experimental implementation only. Retained exactly as written. |
| `Ball_group::parseSimData()` / `simulation_io::parseSimData()` | The member forwards to the namespace function; no caller entering that chain was found. Current CSV loading uses other IO paths. |

The diagnostic members `max_w`, `min_overlap`, and `touched` have no executable
references beyond their default initializers. Their declarations and layout are
unchanged; nearby commented diagnostic code remains intact.

## Declarations without active matching implementations

| Declaration(s) in `ball_group.hpp` | Distinction to preserve |
| --- | --- |
| `setMass(int Ball)`, `setRadii(int Ball)` | The zero-argument overloads are implemented and actively used. Only the int overloads receive this label. |
| Both `pos_and_vel_for_collision_JKR()` overloads | Commented implementations remain in `ball_group.cpp`. Ordinary collision placement is active; the JKR step and initial-force routines are also active. |
| `threeSizeSphere(int)`, `distSizeSphere(int)` | Commented implementations remain in `ball_group.cpp`. |
| `oneSizeSphere(int)` | No active matching definition/call found in current sources. |
| `sim_continue(const std::string&)` | No active matching definition/call found. Existing restart workflows remain active through other functions. |
| Free `worldToLocal(double, const vec3&, const vec3&)`, `localToWorld(double, const vec3&, const vec3&)` | These are not the implemented, actively used `rotation` member functions with the same names. |
| Free `rotateVecA(...)`, `rotateVecInvA(...)` | No active matching definition/call found. |

All twelve declarations are retained. These labels do not add implementations or
change which overload a call resolves to.

## Helpers currently reached by tests, not simulation workflows

| Ball_group method | Extracted implementation / caller evidence |
| --- | --- |
| `pushApart()` | `particle_initialization`; `test_overlap_removal.cpp` |
| `updatePE()` | `potential_energy`; `test_potential_energy.cpp` |
| `wspin()`, `spin()`, `rotAll()` | `aggregate_transformations`; `test_aggregate_transformations.cpp` |
| `calc_group_mass()`, `calc_momentum()`, `getMmax()` | `aggregate_properties`; `test_aggregate_properties.cpp` |
| `getLastLine()` | `simulation_io`; `test_config_io.cpp`. Separate from active `CSVHandler::get_last_line()`. |
| `get_group_L_world()` | Forwards to `rigid.angular_momentum()`; `test_rigid_motion.cpp`. Rigid-state tests also exercise angular momentum directly. |

These are useful utilities with regression coverage. No test is removed or
disabled, and being test-only is not a recommendation to delete a public helper.

## Facades whose underlying algorithms remain active

| Facade | Current callers / active implementation |
| --- | --- |
| `Ball_group::random_offset()` | No member-facade callers found. `collision_setup::pos_and_vel_for_collision()` calls the namespace implementation directly. |
| `Ball_group::calc_max_bolt_velocity()` | No member-facade callers found. `collision_setup::overwrite_v_custom()` calls the namespace implementation directly. |
| `Ball_group::calc_eta_velocity()` | Member facade is exercised by `test_potential_energy.cpp`; speed selection uses the namespace implementation. |
| `Ball_group::calc_group_noncontact_PE()` | Member facade is exercised by `test_potential_energy.cpp`; collision setup actively uses the namespace forwarding path into `potential_energy`. |
| Global `is_touching()` and `moveApart()` | Compatibility functions are exercised by collision tests. Current collision setup calls namespaced helpers directly. |
| CPU `Ball_group::sim_one_step()` | Facade is exercised by `test_cpu_step.cpp` and `test_contact_forces.cpp`; the CPU run loop calls `simulation_runner::step()` directly. The separate GPU version is conditional code. |

Only these particular entry points are marked. The active namespace algorithms
are not marked unused. Other small direct methods such as `get_num_threads()`,
`setGroup()`, `calc_moi()`, and `isAggregation()` have workflow callers and remain
unclassified as unused.

## Already-commented code retained and marked

Twelve inactive implementation blocks in `ball_group.cpp` receive a marker at
their beginning:

- The old `Ball_group(path, bool test)` constructor.
- The alternative `customInit()` implementation.
- The older `set_num_groups()` implementation.
- `calc_mu_scale_factor()` and `zeroSaveVals()`.
- The older `offset()` implementation.
- The old multi-argument `random_offset()` implementation.
- `threeSizeSphere()` and `distSizeSphere()`.
- Both JKR collision-placement overloads.
- `find_whole_file_name()`.

The commented weld-method declarations in the header are marked as a group.
`get_num_threads()` is annotated to distinguish its commented selection policies
from its live return of `attrs.MAXOMPthreads`. Existing inline experimental
physics snippets remain untouched; no code is uncommented or newly commented out.

## Conditional and in-progress paths are not unused

The GPU storage and GPU step/loop blocks are marked conditional. The HDF5 loader
is also conditional. The CPU JKR step has a live runtime branch in
`simulation_runner::run()` and is marked accordingly. MPI reductions and other
conditional paths are not classified as dead because they are absent from the
default CPU build. These annotations do not certify that optional builds work.

The live `customInit()` dispatch branch is retained. Its `if (1)` block is active,
not an unused branch. Likewise, the JKR step's commented alternatives do not make
the surrounding live statements unused. Physics corrections and backend work
remain outside this audit.

## Verification and next decisions

Verification checks that every source change is an added ordinary comment and
that removing those exact added comment lines reproduces the original source
bytes, including preprocessor directives and existing comments. Patch whitespace
and application checks are also performed. No executable behavior is changed, so
no new regression tests are added and no tests, builds, or simulations are run.

To find the annotations:

```bash
rg -n 'AUDIT\[' Collider
```

Each marked item is retained for the user's eventual decision: keep as a utility,
continue implementing it, or retire it in a separate explicitly chosen change.
The next agreed structural task remains the coordinated ownership, copying,
merging, and cleanup review; these annotations authorize no removal.
