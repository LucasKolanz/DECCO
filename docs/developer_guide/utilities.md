# How Collider uses the C++ utilities {#decco_utilities_guide}

Start with the operation you want to change. For example, to change **which approach directions a collision accepts**, start in Collider. To change **how a direction is sampled**, start in random_sampling. To change **which random number comes next after a restart**, inspect random_engine and the caller that saves its state.

The @ref decco_utilities "utilities API" contains a dependency diagram and links to the individual files. Each row below covers a matching header and implementation in the utilities directory.

| Files | Responsibility | Decision made by the caller |
| --- | --- | --- |
| json_io.hpp and json_io.cpp | Read a job directory and apply optional values | Which keys are required, their defaults and physical bounds |
| formatting.hpp and formatting.cpp | Format numbers, labels and headings | Whether a value is for display, a name or a saved record |
| MPI_utilities.hpp and MPI_utilities.cpp | Provide common serial and MPI operations | Which ranks participate and when |
| random_engine.hpp and random_engine.cpp | Own, advance, compare and restore the process-local sequence | When to seed and where to checkpoint |
| random_sampling.hpp and random_sampling.cpp | Turn draws into positions, directions, sizes and speeds | Which physical scale and distribution to use |
| collision_geometry.hpp and collision_geometry.cpp | Construct impact coordinates and test line intersections | How to propose, accept and apply an offset |
| connectivity.hpp and connectivity.cpp | Determine whether all particles form a single component | Whether to retain, retry or reject a stage |
| vec3.hpp and vec3.cpp | Perform Cartesian vector operations | What the components represent and which frame they use |
| matrix3.hpp and matrix3.cpp | Apply and invert three-row matrices | How to construct the inertia tensor |
| rotation.hpp and rotation.cpp | Transform vectors and advance quaternion orientation | Which angular velocity and time interval to supply |

## From input to the first draw

In `Collider/simulation_workflow.cpp`, `set_seed_from_input()` uses `simulation_config::resolved_input()` so an omitted seed inherits the setting from `default_files/default_input.json`. When the user requests the default seed, two ranks can read the clock on opposite sides of a second boundary. The workflow broadcasts rank zero's value before each rank calls random_engine::seed_generators(). Rank zero records that initial seed for provenance.

For an optional key, initialize the destination before using json_io::set_attribute(). An absent key preserves the existing value. A present JSON null still requests a conversion. The template lives in the header so callers can instantiate it for their destination types. Keep physical validation in the configuration code, where the units and simulation mode are known.

When reporting a setting, formatting::scientific() builds a string on a temporary stream. A diagnostic printed with three decimal places therefore leaves later output precision unchanged. The utility formatting::decimal_prefix() takes a character count for a name fragment. The sign and decimal point consume characters. Two inputs can share a fragment, so recover settings from the job input.

## From scalar draws to particle positions

In `Collider/particle_initialization.cpp`, `sphereInit()` calls random_sampling::rand_vec3() to place a particle. `placeBalls()` also calls it when retrying placement. Follow one position through the implementation.

1. Draw a value uniformly between the lower bound and the cube of the outer radius. Take its cube root. This weights shells by volume because enclosed volume scales with radius cubed.
2. Call random_sampling::rand_unit_vec3(). It requests three Gaussian components in x, y, z order and normalizes the result. Their joint distribution is rotationally symmetric, so the direction is isotropic.
3. Multiply the direction by the sampled radius. Collider stores the position and decides whether overlap requires another attempt.

The second argument of `rand_vec3` is named `inner_radius` but holds **a cubed radius** [cm³]. For an inner radius of 2 cm and an outer radius of 5 cm, the call is `rand_vec3(5.0, 8.0)`. The one-argument calls above use zero.

### Why the Gaussian draw lives in the engine

random_engine::random_gaussian() passes the engine directly to a temporary normal distribution. Some normal distributions cache a second variate. Destroying the distribution after the call keeps that cache out of the next draw. A persistent distribution would require reviewing what the checkpoint stores.

The private helpers `maxwell_density` and `lognormal_density` in random_sampling.cpp only evaluate densities. The surrounding rejection loops draw a candidate and a test height until the candidate is accepted. Changing a proposal bound can alter every later particle even with the same seed. In particular, `lognorm_dist` divides the proposal by the mode before testing it. The resulting upper bound is `20 × sigma`. Check seeded output before changing that scaling.

## From a proposed offset to a collision

Both offset paths use the `geometry::` namespace from collision_geometry.hpp. For a prescribed impact parameter, `Ball_group::offset()` resolves the requested distance along the second axis of the impact plane. For a negative impact parameter, `Collider/collision_setup.cpp` calls `random_offset()`. The search diagram in collision_geometry.cpp shows the retry loop.

1. geometry::local_coordinates() aligns its first basis axis with projectile center-of-mass velocity. The other axes span the impact plane. A zero velocity or a direction parallel to global z makes this construction degenerate.
2. Collider draws two transverse offsets. geometry::perpendicular_shift() combines the second and third **columns** of the basis into a world displacement [cm].
3. For each candidate particle pair, geometry::line_sphere_intersect() tests the shifted projectile center against a sphere with radius equal to the sum of both particle radii. Tangency counts. A hit behind the starting point also counts because the test uses an infinite line.
4. If no pair passes, Collider draws another pair of offsets. After acceptance, Collider translates the projectile.

**Offset sign convention.** The search tests `projectile.pos[i] - shift`. Once a pair passes, `projectile.move(-shift)` applies that same displacement to every projectile center. The function returns `shift`, so negate the logged offset to recover the translation applied by this call.

## From a pair test to aggregate acceptance

connectivity::is_connected() answers a different question from the line test. It uses current center separations and accepts an edge only when the separation is strictly less than `1.01 × (R_i + R_j)`. A chain A–B–C passes even if A and C are far apart. Removing the B–C edge isolates C when there is no A–C edge.

The traversal starts at particle zero, queues each reachable particle once and stops as soon as every particle is reachable. It uses linear temporary storage. It compares the supplied Cartesian coordinates directly, so periodic images need separate consideration. Review both `Collider/simulation_io.cpp` and `data/data_discovery.cpp` before changing the cutoff. The same decision affects stage acceptance and legacy restart selection.

## From world torque to body rotation

In `Collider/rigid_body_dynamics.cpp`, follow the calculation of angular acceleration for a group.

1. rotation::worldToLocal() converts world torque and angular velocity to the body frame.
2. matrix3::multiply() forms angular momentum `L = I ω` using the body inertia tensor. Each vec3 in the tensor is a **row**. The impact basis above stores axes in columns.
3. Subtract the gyroscopic term `ω × L` from the body torque, then multiply by the inverse body inertia. rotation::localToWorld() returns the resulting acceleration to world coordinates.
4. In `Collider/rigid_body_state.cpp`, `RigidBodyState::half_step()` converts the half-step world angular velocity to body components. rotation::exponential_integrate() uses that velocity over the full interval [s] and normalizes the resulting orientation.

Two implementation choices matter during maintenance. First, matrix3::inverse() terminates for determinants at or below `1e-100`, including negative determinants. Second, the body increment multiplies the existing orientation on the right. The compound expression `q *= dq` currently computes `dq * q`. Rotations about different axes generally do not commute.

## From an active sequence to a restart

Every MPI rank advances its own engine before receiving rank zero's draw. Identical returned values alone cannot establish that the local engines agree. Keep draw calls on one thread per process and in matching order across ranks, including retries.

| Operation | Who calls it | Effect |
| --- | --- | --- |
| MPIsafe_print() | Any rank | Only rank zero writes. Other ranks can skip this call. |
| MPIsafe_bcast_string() | All ranks with the same root | Broadcasts the length and then any characters. |
| MPIsafe_all_true() | All ranks | Returns whether every rank supplied true. |
| random_engine::serialize_rng_state() | Any rank independently | Captures the local engine without advancing it. |
| random_engine::shared_rng_state() | All ranks at the same boundary | Compares each serialized state with rank zero's copy and reports disagreement. |

In `Collider/simulation_restart.cpp` the save path obtains the shared state before rank zero publishes the restart. On resume, each rank saves its previous engine, reads the restart and restores the saved sequence. The ranks check agreement before rank zero verifies the trajectory boundary. If validation fails, the previous engine is restored. The checksum helper detects accidental changes to the stored payload. The cross-rank check detects disagreement between live engines.

For a serial build, rank and size are zero and one respectively. Broadcasts leave values unchanged. A serial test therefore cannot expose a missing collective. See [Random state for DECCO restarts](../random_state.md) for replay requirements and MPI checks.

## Choose a verification target

Run these commands from the repository root when changing behavior.

| Change | Check |
| --- | --- |
| Header dependencies, math, geometry, connectivity, input, formatting or random sequence | `bash VerificationTesting/unit_tests.sh utilities` |
| Collision placement or approach direction | `make -C Collider check-collision-setup check-collision-placement` |
| Frame transformations or inertia | `make -C Collider check-rigid-body check-rigid-dynamics` |
| Restoring an interrupted stage | `make -C Collider check-restart` |

The utilities target checks header compilation, random state and standalone utilities. For a change to a sampling loop, also compare a seeded run through the affected Collider path. The sampler checks in `VerificationTesting/test_rng_state.cpp` cover specific draw sequences. A caller can still introduce an extra draw outside those sequences.
