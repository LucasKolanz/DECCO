# Welded rigid-body dynamics {#decco_rigid_guide}

With `weld` enabled, each group moves as a single body. Its monomers
still provide the surface geometry for collisions. A force on one
monomer can translate and rotate every member of its group. Two groups
that touch retain separate identities during the step.

The CPU linear hysteretic model supports welding with either van der
Waals attraction or no attraction. The Wada and GPU paths exclude
welding. See @ref decco_rigid_body for the API and @ref decco_math_weld
for the connection to the collision model.

## Which state determines the motion?

`Ball_group` owns a `RigidBodyState` by value. For particle `i`, use
`g = group[i]` to find the pose. Only `offset_body` uses the particle
index inside `rigid`. A copy owns independent vectors. `resize` retains
existing entries where possible, and `release` frees the vector storage.

| Field in `rigid` | Coordinates | When it changes |
| --- | --- | --- |
| `mass[g]`, `moi_body[g]`, `moi_inv_body[g]` | Mass and inertia about the center in body axes | When building the body |
| `offset_body[i]` | Member center relative to group center in body axes | When building the body |
| `pos[g]`, `q[g]` | World center and body-to-world orientation | During drift |
| `velh[g]`, `wh[g]` | World translation and spin at the half step | First kick |
| `acc[g]`, `aacc[g]` | World linear and angular acceleration | Cleared during drift and replaced after force evaluation |
| `vel[g]`, `w[g]` | World translation and spin at the full step | Initialization and final kick |

Write @f$R@f$ for the rotation represented by `q[g]`.
`localToWorld` applies @f$R@f$ and `worldToLocal` applies @f$R^T@f$.
For a fixed body offset @f$\mathbf b_i@f$, the world lever arm is
@f$\vec\rho_i=R\mathbf b_i@f$. Thus a rotating group changes
its world lever arms even when its inertia in body axes stays constant.

## Building a fresh body

The two-cluster setup labels the target 0 and the projectile 1 when
welded. For growth, check the labels after assembling the candidate
stage (see @ref decco_collision_guide). Allocate a slot for every group
before initialization. Labels must cover zero through `num_groups - 1`
without gaps. The mass summation indexes these slots directly and
terminates for a group mass at or below @f$10^{-50}@f$ g.

`init_weld_vectors` clears group accelerations and sets each quaternion
to identity. The initial body axes therefore coincide with the world
axes. They need not be principal axes. For one group, let @f$m_i@f$
and @f$J_i@f$ denote member mass and scalar spin inertia. Compute the
center and offsets from the particle positions.

@f[
 M=\sum_i m_i,\qquad \mathbf X=\frac{\sum_i m_i\mathbf x_i}{M},
 \qquad \mathbf b_i=R^T(\mathbf x_i-\mathbf X).
@f]

`calc_group_moi_local` adds each sphere's own inertia and the parallel
axis contribution. With identity matrix @f$E@f$, the tensor is

@f[
 I_b=\sum_i\left[J_i E+
 m_i\left((\mathbf b_i\cdot\mathbf b_i)E-\mathbf b_i\mathbf b_i^T\right)\right].
@f]

Store this tensor and its inverse. Compute the center velocity before
solving for spin so that the orbital term uses relative velocities.

@f[
 \mathbf V=\frac{\sum_i m_i\mathbf v_i}{M},\qquad
 \mathbf L=\sum_i\left[(\mathbf x_i-\mathbf X)\times
 m_i(\mathbf v_i-\mathbf V)+J_i\vec\omega_i\right].
@f]

`group_w_from_monomer` builds the world tensor from particle geometry and
solves @f$\vec\omega=I_w^{-1}\mathbf L@f$, where @f$I_w=R I_b R^T@f$.
This matches the input linear and angular momenta. If the supplied
velocities include internal vibration, a single rigid velocity field
cannot reproduce that motion or its kinetic energy. Initialization
leaves the particle arrays intact. The integration routines reconstruct
the constrained motion as they advance.

## One welded CPU step

@dot
digraph welded {
  rankdir=TB;
  node [shape=box, style="rounded,filled", fillcolor="#edf5fb", fontname="Helvetica"];
  kick [label="Kick body velocities to the half step"];
  drift [label="Drift centers and rotate bodies"];
  members [label="Rebuild member positions and half-step velocities"];
  pairs [label="Evaluate pairs across groups"];
  loads [label="Sum particle loads across ranks when using MPI"];
  bodies [label="Compute group accelerations"];
  finish [label="Finish body velocities and rebuild member velocities"];
  kick -> drift -> members -> pairs -> loads -> bodies -> finish;
}
@enddot

### Rotate and reconstruct

`RigidBodyState::half_step` advances both velocities by half a timestep
using the old accelerations. It drifts the center by
@f$\Delta t\,\mathbf V_h@f$ and clears the group accelerations.
For the rotation, transform the half-step spin with the old pose.
Let @f$\mathbf u=R^T\vec\omega_h@f$ and
@f$\theta=|\mathbf u|\Delta t/2@f$. The scalar-first increment acts
on the right because its axis is expressed in body coordinates.

@f[
 \delta q=\left(\cos\theta,\frac{\sin\theta}{|\mathbf u|}\mathbf u\right),
 \qquad q_{\mathrm{new}}=\frac{q\,\delta q}{|q\,\delta q|}.
@f]

At zero spin, `rotation::exponential_integrate` uses @f$\Delta t/2@f$
for the ratio, giving an identity increment. With the updated orientation,
`half_step_updates` reconstructs the members and clears their accelerations.

@f[
 \mathbf x_i=\mathbf X_{\mathrm{new}}+R_{\mathrm{new}}\mathbf b_i,\quad
 \mathbf v_{i,h}=\mathbf V_h+\vec\omega_h\times(R_{\mathrm{new}}\mathbf b_i),
 \quad \vec\omega_{i,h}=\vec\omega_h.
@f]

### Convert particle loads to group loads

Pair traversal skips members of the same group before updating pair
history. On an MPI step, `linear_step` sums both particle acceleration
arrays across ranks before reducing them to bodies. At this point
`acc[i]` and `aacc[i]` encode the loads from the pair calculation.
They do not describe the constrained acceleration of that member.

@f[
 \mathbf F_i=m_i\mathbf a_i,\qquad
 \mathbf A=\frac{\sum_i\mathbf F_i}{M},\qquad
 \vec\tau=\sum_i\left[(R_{\mathrm{new}}\mathbf b_i)\times\mathbf F_i+
 J_i\vec\alpha_i\right].
@f]

The last term carries the contact torque about each monomer's own
center. A force applied to the center of a one-member group has zero
lever arm, yet an intrinsic torque can still spin that group.

### Evaluate the gyroscopic term and finish the step

At the current pose, define @f$\mathbf u=R^T\vec\omega@f$. The function
`calc_alpha` evaluates Euler's equation in body axes and returns the
angular acceleration in world axes.

@f[
 f(\vec\omega)=R I_b^{-1}\left[R^T\vec\tau-
 \mathbf u\times(I_b\mathbf u)\right].
@f]

During fresh initialization, `group_accs_from_monomer(0,false)` uses
@f$f(\vec\omega_0)@f$ directly. During a step, the `true` branch uses
the drifted orientation and the same torque for both evaluations.

@f[
 \vec\omega_p=\vec\omega_h+\frac{\Delta t}{2}f(\vec\omega_h),
 \qquad \vec\alpha_{\mathrm{new}}=f(\vec\omega_p).
@f]

`full_step` starts from the half-step velocities again. Using the
predictor as the starting value here would apply an extra kick.

@f[
 \mathbf V_{\mathrm{new}}=\mathbf V_h+\frac{\Delta t}{2}\mathbf A,\qquad
 \vec\omega_{\mathrm{new}}=\vec\omega_h+\frac{\Delta t}{2}\vec\alpha_{\mathrm{new}}.
@f]

`advance_velocities` reconstructs particle velocities and spins with
these full-step values at the same pose. See @ref decco_integration_guide
for recording order and timestep selection.

## Two reproducible checks

Both examples come from `VerificationTesting/test_rigid_dynamics.cpp`
and use cgs units with the initial body axes aligned to the world.

### How much torque reaches the group?

The first group has two unit-radius spheres. The table gives the
nonzero components of the loads after setting group spin to zero.

| Member | Mass | Center x | Spin inertia | Acceleration y | Force y | Orbital torque z | Intrinsic torque z |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 1 | -3 | 0.4 | -2 | -2 | 6 | 2 |
| 1 | 3 | 1 | 1.2 | 2 | 6 | 6 | 6 |

The center is at zero. Both angular accelerations are 5 along z.
The group accelerates along y at @f$4/4=1@f$. The z inertia is
@f$9+3+0.4+1.2=13.6@f$, so the z angular acceleration is
@f$(12+8)/13.6=25/17@f$. A result of @f$12/13.6@f$ would indicate
that the intrinsic torques were dropped.

### Why can an unloaded body accelerate angularly?

The second check substitutes a diagonal inertia with entries
@f$(2,3,4)@f$ and sets the torque to zero. At spin @f$(1,2,3)@f$,
angular momentum is @f$(2,6,12)@f$. The two vectors are not parallel.
The cross product is @f$(6,-6,2)@f$, so the initial acceleration is
@f$(-3,2,-0.5)@f$. With that same spin at the half step and a timestep
of 0.2 s, the predictor gives @f$(0.7,2.2,2.95)@f$. Re-evaluating
gives approximately @f$(-3.245,1.376667,-0.385)@f$. The test also
rotates the fixture by 90 degrees about z to catch frame errors.

## Restart and verification

The simulation checkpoint stores a body offset per member and a body
row per group, including the orientation, both velocity levels,
accelerations, mass and both inertia matrices. Restore those fields
together. Calling `init_weld_vectors` on restored state would reset
the orientation and accelerations. See @ref decco_data_guide.

For a trajectory, check within-group distances against their initial
values. For an isolated system, track total linear and angular momentum
about a fixed origin. `angular_momentum(g)` returns only the spin
contribution. Include the orbital term once per group.

@f[
 \mathbf P=\sum_g M_g\mathbf V_g,\qquad
 \mathbf L_O=\sum_g\left[(\mathbf X_g-\mathbf O)\times M_g\mathbf V_g+
 R_g I_{b,g}R_g^T\vec\omega_g\right].
@f]

Use full-step values throughout. Individual bodies exchange momentum
in a collision, so evaluate conservation over all interacting groups.
For a freely rotating body, compare world angular momentum over time
even when the components of angular velocity vary.

Run the focused checks from the repository root.

```bash
make -C Collider check-rigid-body check-rigid-dynamics
make -C Collider check-motion-integration check-cpu-step check-restart
```
