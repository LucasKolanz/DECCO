# Building aggregates and setting up impacts {#decco_collision_guide}

A growth job builds a seed population once, then adds a projectile for
each candidate stage. A `collider` job starts with two supplied aggregates.
Both paths use `collision_setup` for speed and placement. The difference
matters when interpreting the velocities in the first saved frame.

See @ref decco_collision_setup for the API and @ref decco_startup_guide
for how a job selects a fresh or resumed stage. The paths below describe
fresh collision preparation. A checkpoint restores an existing placement.

@dot
digraph preparation {
  graph [bgcolor="transparent", nodesep=0.28, ranksep=0.34, pad=0.1];
  node [shape=box, style="rounded,filled", fillcolor="#eef5fc", color="#416785", fontname="Helvetica", fontsize=11, margin="0.15,0.08"];
  edge [fontname="Helvetica", fontsize=10, color="#415975", arrowsize=0.7];
  grow [label="Growth\nCenter the current target"];
  source [label="Select or generate the projectile"];
  supplied [label="Collider\nLoad and center both sources"];
  speed [label="Resolve speed using both masses", fillcolor="#fff1ce"];
  clear [label="Clear source velocities and spins"];
  place [label="Add velocity increments\nApply offset and remove overlap"];
  merge [label="Merge target first, then projectile\nPrepare the combined stage", fillcolor="#dbf1ec"];
  grow -> source -> speed;
  supplied -> speed;
  speed -> clear [label="collider"];
  speed -> place [label="growth"];
  clear -> place -> merge;
}
@enddot

## Choose the projectile

| Job | Projectile source | Example starting with four particles |
| --- | --- | --- |
| `BPCA` | Generate one monomer from settings in the target output directory. Use the target interaction selection. | Next candidate has 5 particles. |
| `BCCA`, `symmetric=true` | Copy the target, then center the copy. | Next candidate has 8 particles. |
| `BCCA`, `symmetric=false` | Select an external stage with the target particle count. | Load stage 4 and form a candidate with 8 particles. |
| `BAPA`, `M=2` | Generate a pair locally using the output directory's settings. | Next candidate has 6 particles. |
| `BAPA`, fixed `M>=3` | Load stage `M` from a selected projectile directory. | With `M=3`, the candidate has 7 particles. |
| `collider` | Load `projectileName` and `targetName` with their source settings. | A supplied three-particle projectile gives 7 particles. |

**For one monomer per collision, set `"simType": "BPCA"`.** A new BAPA
job with fixed `M=1` raises an error before the workflow starts. The
growth helpers also reject that request from C++ callers. Source parsing
still accepts historical metadata so a saved aggregate can be reused.

`genBalls` controls the seed count and `N` controls the growth target.
The projectile builder uses the selected size without trimming the
projectile to fit `N`. For example, starting at 2 with symmetric BCCA
and a target of 7 produces candidates of 4 and 8 if each succeeds.

### Variable size and external directories

A negative `M` selects `M_range`, a string such as `"3:8"`. The sampler
uses a lognormal mode of 2 and log width of 0.75. It checks the continuous
draw against the inclusive bounds, rounds it, then checks the integer
again. This differs from drawing integers uniformly. The current
`lognorm_dist` proposal has a numerical ceiling of 20 times the width,
so this path can yield at most 15 particles. A range entirely above 15
cannot succeed. Growth exits after 10,000 unsuccessful size draws. For
a specific large projectile, set a fixed `M`.

A mixed-size run can still draw a single monomer. In that case the BPCA
helper resolves the speed and places the monomer once. Older versions
applied the BAPA placement again. The first such draw changes both the
trajectory and the subsequent random sequence relative to those versions.
Record the code revision when comparing mixed-size runs.

For external projectiles, use a `random_folder_template` such as
`/data/job{id}/N_{n}/`. Each brace pair selects an existing numeric
suffix for the preceding directory prefix. For example, `job12/N_3/`
matches. The labels inside braces do not bind values across placeholders.
Keep the trailing slash because the marker lookup concatenates filenames.

- Asymmetric BCCA polls for `<count>_checkpoint.txt` every ten seconds
  with a threshold of 86,400 s, then constructs the projectile from the
  selected stage. The marker alone does not validate the trajectory.
- BAPA loads a selected external stage directly. Check that its files
  are ready before launching a job that can draw that size.

## Generate the initial particles

`particle_initialization::generate_ball_field` allocates storage and
initializes material, radii, masses and pair properties. `sphereInit`
sets solid-sphere inertias, clears spin and samples positions before
applying count-specific placement. `calc_helpfuls` refreshes cached
properties. The fresh growth initializer calls `placeBalls` again.

For `radiiDistribution = constant`, every radius is `scaleBalls` in cm.
For lognormal radii let @f$s@f$ be `scaleBalls` and @f$\sigma@f$ be
`lnSigma`, the standard deviation of the natural logarithm. The sampler
receives the mode

@f[
 r_{\mathrm{mode}}=s\exp(-5\sigma^2/2).
@f]

The untruncated lognormal has log location
@f$\ln s-3\sigma^2/2@f$, so @f$\mathrm{E}[r^3]=s^3@f$.
This explains the volume scale. A finite realization need not have the
same mass as a constant-radius population. The actual rejection sampler
also has a finite proposal bound. With density in g/cm³, mass in g and
moment of inertia in g cm², each monomer uses

@f[
 m_i=\frac{4\pi}{3}\rho_i r_i^3,\qquad I_i=\frac25 m_i r_i^2 .
@f]

Linear contact uses the configured density. Wada uses the material
density of each particle. Imported aggregates retain their particle
radii and masses.

### Placement before centering

| Seed | Behavior of `placeBalls` |
| --- | --- |
| One particle | Set the position to `(0, 1e-5, 0)` cm. |
| Two, linear contact | Place the centers on opposite sides of the origin along y. Start at rest with a surface gap of `2.02e-6` cm. |
| Two, Wada | Use an initial overlap of `2.02e-8` cm for ordinary monomer sizes. The two y velocities are -0.1 and +0.1 cm/s. |
| More than two | On strict overlap, resample the higher-index center. A pass with zero overlaps ends the search. |

The two-body values assume `genBalls > 1`. Only then does the second
particle receive its explicit assignment. The random position draws
before these assignments still advance the generator.

For a larger seed, initial centers are uniform by volume in a ball of
radius `spaceRange`. The radius of a draw is
@f$\mathrm{spaceRange}\,U^{1/3}@f$ for uniform @f$U@f$ between zero and
one. If a pass reaches the attempt threshold or detects more than
@f$\lfloor 1.5n\rfloor@f$ overlaps, the code increases `spaceRange` by
`spaceRangeIncrement` and redraws all centers. Both settings are lengths
in cm. The loop resets its counter when expanding, so `attempts` is not
a global bound on position draws.

## Select the relative speed

`collision_setup::overwrite_v_custom` applies the first applicable row.

| Condition | Speed selection |
| --- | --- |
| Positive `eta` | Use the energy estimate in @ref decco_force_math. Additional attraction is required. This takes precedence over positive temperature. |
| Otherwise, positive `temp` | Draw a Maxwell–Boltzmann speed using the **projectile mass** and temperature in K. |
| Otherwise | Keep `v_custom` in cm/s. A negative sentinel produces a diagnostic. Provide a positive speed for a directed collision. |

The thermal speed scale is @f$a=\sqrt{k_B T/m_p}@f$. The sampler tests
a density proportional to @f$v^2\exp[-v^2/(2a^2)]@f$ with a finite proposal
bound. For the same temperature, quadrupling the projectile mass halves
the scale. A specific draw still depends on the random sequence.

For positive requested speed @f$v@f$, projectile and target masses
@f$m_p,m_t@f$ and approach direction @f$\mathbf e@f$, the increments are

@f[
 \Delta\mathbf v_p=\frac{m_t}{m_p+m_t}v\mathbf e,\qquad
 \Delta\mathbf v_t=-\frac{m_p}{m_p+m_t}v\mathbf e .
@f]

Their total momentum increment is zero. They increase the relative
velocity vector by @f$v\mathbf e@f$. The two-source `collider` path clears
velocities and spins before placement, so the relative speed after the
kicks is @f$v@f$. Growth retains existing velocities. Compare the change
in velocity when testing growth.

## Reconstruct the geometry

Growth draws an isotropic unit direction. The supplied two-aggregate
collision uses @f$\mathbf e=(-1,0,0)@f$. The projectile first moves by
@f$-(R_p+R_t)\mathbf e@f$. The target radius is refreshed and the projectile
uses its cached `initial_radius`. For a multi-particle group, `getRadius`
returns the largest center-to-center distance from the group center of
mass to a monomer center. For one particle it returns that particle's radius.

### Fixed impact parameter

For `impactParameter` @f$b\ge 0@f$, the magnitude of the transverse shift is

@f[
 B=b[(R_p+r_{p,\max})+(R_t+r_{t,\max})] .
@f]

The maximum monomer radius is added even for a single particle. The
local transverse axis is the normalized cross product of the projectile
center-of-mass velocity after the kick with the global z axis. The
projectile moves along the negative of that transverse axis. A zero
velocity or one parallel to z cannot define this basis. A fixed offset
does not check that a porous target will be struck.

**Worked example.** Start two single spheres at the origin at rest.
Use projectile and target radii of 1 and 2 cm, masses of 1 and 4 g,
a speed of 5 cm/s and `impactParameter = 0.25` in `collider` mode.

| Quantity before merging | Projectile | Target |
| --- | --- | --- |
| x velocity (cm/s) | -4 | +1 |
| x momentum (g cm/s) | -4 | +4 |
| Position (cm) | (3, -1.5, 0) | (0, 0, 0) |

The axial translation is 3 cm. The transverse displacement is
`0.25 * [(1 + 1) + (2 + 2)] = 1.5` cm. Centering the combined system
changes the absolute coordinates while preserving their difference.

### Random impact and overlap removal

A negative `impactParameter` selects a rejection search. Draw two
transverse coordinates independently in the square with half-width
`projectile.getRadius(...) + target.getRadius(...)`. Accept a shift if
any shifted projectile monomer's line intersects a sphere about a target
monomer with radius equal to the sum of their radii. The test includes
tangency and uses the entire line in both directions. It does not predict
the outcome of the integrated trajectory.

`random_offset` applies the negative shift itself. Applying the return
value a second time changes the geometry. Both fixed and random placement
finish with `moveApart`. While any cross pair strictly overlaps, translate
the entire projectile backward by the smaller cached minimum radius times
the approach vector. Exact touching is allowed. Neither search has an
iteration limit. Check nonempty groups, positive minimum radii and a
well-defined velocity basis if placement stalls.

## Hand off to the next stage

`aggregate_growth::append_projectile` centers and modifies its target.
It copies target particles first, appends the projectile and carries the
target settings into the combined group while retaining the new counts.
It initializes pair properties, calibrates with a speed argument of at
least 1 cm/s, evaluates initial forces and centers the result. The speed
floor for calibration leaves the applied collision velocities unchanged.
See @ref decco_storage_guide for pair-history remapping.

The v2 workflow builds each candidate from a copy of the current target.
It accepts a successful candidate and retries a disconnected one up to
the configured failure limit. To compare two setups, check the source
stage, seed, size selection and pre-merge positions before comparing
the integrated trajectories.

## Focused checks

From the repository root, run

```bash
make -C Collider check-config-io check-particle-initialization
make -C Collider check-collision-setup check-collision-placement
make -C Collider check-aggregate-properties check-aggregate-transformations
```

The configuration tests cover the fixed BAPA rejection, source
compatibility and a sampled monomer against one BPCA placement. The
collision tests exercise speed precedence, momentum, offsets, strict
overlap and exact tangency. For long growth comparisons, use the
procedures in `VerificationTesting/README_verification_jobs.md`.
