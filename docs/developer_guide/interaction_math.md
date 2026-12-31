# Forces, torques and recorded energies in Collider {#decco_force_math}

To reconstruct a CPU pair interaction, first choose the row matching the
job. Each row lists contributions for **one unordered pair**. Sum these
once when comparing with the potential energy in a saved frame.

| Contact | Additional attraction | Force on A | Recorded pair energy |
| --- | --- | --- | --- |
| `linearHysteretic` | `none` | Spring and kinetic sliding during overlap | Spring |
| `linearHysteretic` | `vdw` | Same contact plus attraction at every separation | Spring plus Hamaker |
| `wada` | `none` | JKR normal and Wada sliding while engaged | Normal, sliding, rolling and incremental twist |

Rolling also produces torques. In Wada, adhesion is intrinsic to the
normal law. The CPU implementation rejects additional vdW for Wada.
See @ref decco_interaction_guide for execution order and
@ref decco_configuration_defaults for input names and model support.

## How the equations relate to the papers

- **T** — L. Kolanz, D. Lazzati and J. Guidos, [Effect of Temperature on the
  Structure of Porous Dust Aggregates Formed by Coagulation](https://arxiv.org/abs/2509.13449v2),
  §2.1, Eqs. (1)–(3). These give the attraction, gap floor and restitution.
- **P** — L. Kolanz and D. Lazzati, *Effect of Non-Spherical Projectiles on
  the Structure of Porous Dust Aggregates Formed by Coagulation*, manuscript
  dated December 27, 2026, §2.1, Eqs. (1)–(6). These give restitution,
  attraction and the rigid-body reduction.

Both studies describe the linear contact model. P compares it with
adhesive contact. The detailed JKR and Wada equations below follow the
DECCO kernels, including their history rules and initialization constants.
The numerical examples use study values to illustrate the equations.
For a specific run, read the resolved inputs and calibrated coefficients.

## Geometry and signs

Use CGS throughout. Lengths are in cm, masses in g, time in s, forces in
dyn, torques in dyn cm and energies in erg. For distinct centers define

@f[
 \mathbf d=\mathbf x_B-\mathbf x_A,\quad d=|\mathbf d|,\quad
 \mathbf e=\mathbf d/d,\quad S=r_A+r_B,\quad \delta=S-d .
@f]

Positive overlap means compression. The unit vector @f$\mathbf e@f$ points
toward B from A. The JKR normal is @f$\mathbf n=-\mathbf e@f$.
Use the advanced positions and the full-step velocities and spins supplied
to `pair_interactions::apply`. B receives the opposite force. Each particle
receives its own torque about its center. Divide by mass and scalar moment
of inertia, respectively, to obtain the acceleration contributions.

## Van der Waals attraction {#decco_math_vdw}

T (1)–(2) and P (2) give the signed radial force. In
`interactions/van_der_waals.hpp` the helpers return its attractive magnitude.
For Hamaker constant @f$H@f$ (`Ha`, erg), define the effective separation

@f[
 h=\max(-\delta,h_{\min}),\quad z=S+h,\quad
 D_+=z^2-S^2=h(h+2S),\quad D_-=D_++4r_A r_B .
@f]

The parser multiplies `h_min` by `scaleBalls`. The kernel uses the
factored denominators for force. Its contribution to A points along
@f$+\mathbf e@f$, consistent with the negative outward force in T.

@f[
 F_H=\frac{H}{6}\frac{64r_A^3r_B^3z}{D_+^2D_-^2},\qquad
 \mathbf F_{H,A}=F_H\mathbf e .
@f]
@f[
 U_H=-\frac H6\left(
 \frac{2r_A r_B}{D_+}+\frac{2r_A r_B}{D_-}
 +\ln\frac{D_+}{D_-}\right).
@f]

**Check the gap before differentiating energy.** Above the floor,
@f$dU_H/dd=F_H@f$. Below it, the reported potential is constant in actual
separation while the attractive force stays at its limiting magnitude.
For example, using T's floor of @f$5\times10^{-6}@f$ cm, touching spheres
and spheres separated by @f$10^{-6}@f$ cm have identical vdW magnitudes
and energies at fixed radii. A dry job skips both terms.

## Linear hysteresis and kinetic friction {#decco_math_linear}

### Loading, unloading and rebound

In `interactions/linear_hysteretic.hpp` contact requires @f$\delta>0@f$.
Initialization uses @f$k_{\mathrm{in}}@f$. During integration a smaller distance
than the previous stored distance selects loading. Equal or larger distance
selects unloading. Separated pairs still update distance history.

@f[
 k_{\mathrm{out}}=\epsilon^2 k_{\mathrm{in}},\qquad
 N=\frac{k\delta}{2},\qquad \mathbf F_{N,A}=-N\mathbf e .
@f]

Here @f$k@f$ is in dyn/cm and @f$\epsilon@f$ is `cor`. For a dry head-on
impact with fixed branch stiffnesses and peak compression @f$\delta_m@f$,
integrating the load gives the magnitudes of the work on each branch.

@f[
 W_{\mathrm{in}}=\frac{k_{\mathrm{in}}\delta_m^2}{4},\quad
 W_{\mathrm{out}}=\frac{k_{\mathrm{out}}\delta_m^2}{4},\quad
 \frac{v_{\mathrm{rebound}}}{v_{\mathrm{approach}}}=
 \sqrt{\frac{W_{\mathrm{out}}}{W_{\mathrm{in}}}}=\epsilon .
@f]

This recovers T (3) and P (1) in the continuous limit. For the value
@f$\epsilon=0.4@f$ in P, the unloading stiffness and recovered normal
energy are each 16% of their loading counterparts. Attraction and
tangential motion can change the observed collision outcome.

**Recorded spring energy.** The diagnostic `potential` returns
@f$U_{\mathrm{spring}}=k\delta^2/2@f$. This is twice the work to reach the same
overlap along a branch with fixed @f$k@f$. It also changes when the branch
switches. Use the work ratio above for restitution and the diagnostic
expression when reproducing a frame.

### Sliding force and rolling couple

Define arms and slip using the existing unequal-radius convention.
Both spin terms in the slip use A's arm.

@f[
 \mathbf l_A=\frac{r_A}{S}\mathbf d,\quad
 \mathbf l_B=-\frac{r_B}{S}\mathbf d,\quad
 \mathbf v=\mathbf v_B-\mathbf v_A .
@f]
@f[
 \mathbf u=\mathbf v-(\mathbf v\cdot\mathbf e)\mathbf e
 -(\vec\omega_A+\vec\omega_B)\times\mathbf l_A,\qquad
 \mathbf F_s=\mu_s N\frac{\mathbf u}{|\mathbf u|}.
@f]

Here @f$\mu_s@f$ (`u_s`) is the kinetic coefficient called
@f$\mu_k@f$ in T. Set @f$\mathbf F_s=0@f$ for slip speeds at or below
@f$10^{-13}@f$ cm/s. Both friction laws scale with the spring load alone.

@f[
 \mathbf w=\vec\omega_A-\vec\omega_B,\quad
 \mathbf q=\mathbf w\times\mathbf l_A,\quad
 \mathbf C=\frac{\mathbf l_A-\mathbf l_B}{2}\times
 \left(-\mu_r N\frac{\mathbf q}{|\mathbf q|}\right).
@f]

Set the couple to zero when the relative spin magnitude is at most
@f$10^{-13}@f$ rad/s or the cross product vanishes. Pure axial spin
therefore produces no rolling resistance. T uses `u_s` = 0.1 and
`u_r` = 0.00001. The resulting torques are

@f[
 \vec\tau_A=\mathbf l_A\times\mathbf F_s+\mathbf C,\qquad
 \vec\tau_B=\mathbf l_B\times(-\mathbf F_s)-\mathbf C .
@f]

Only sliding adds a tangential translational force. Neither kinetic term
stores elastic energy. As a sign check, the torques sum to
@f$\mathbf d\times\mathbf F_s@f$, canceling the orbital torque of the
two sliding forces.

## Adhesive normal contact {#decco_math_jkr}

### Pair properties and contact lifetime

See @ref decco_contact_reference for a numerical check of both materials
and the distinction between the stored reference radius and zero normal load.

`jkr_initialization.cpp` reads Young's modulus @f$E_i@f$, shear modulus
@f$G_i@f$ (both dyn/cm²), Poisson ratio @f$\nu_i@f$ and surface energy
@f$\gamma_i@f$ (erg/cm²) for the selected material. Sums run over A and B.

@f[
 \frac1R=\sum_i\frac1{r_i},\quad
 \frac1{m_*}=\sum_i\frac1{m_i},\quad
 \frac1{E_*}=\sum_i\frac{1-\nu_i^2}{E_i},\quad
 \Gamma=\gamma_A+\gamma_B .
@f]
@f[
 \frac1G=\sum_i\frac1{G_i},\qquad
 \frac1{G_*}=\sum_i\frac{2-\nu_i}{G_i},\qquad
 a_0=\left(\frac{9\pi\Gamma R^2}{E_*}\right)^{1/3}.
@f]

The code stores @f$G@f$ as `reducedG` and @f$G_*@f$ as `reducedGstar`.
Keep the reference radius @f$a_0@f$ separate from the instantaneous
contact radius @f$a@f$. Define the signed break overlap by

@f[
 \alpha=\frac{2\pi\Gamma R^2}{E_*},\qquad
 \delta_b=-\frac{3}{4R}\sqrt[3]{\frac14}\,\alpha^{2/3}.
@f]

`interactions/wada_contact.hpp` initializes only overlapping pairs and
clears both directions otherwise. During integration the two stored
directions determine whether a previously formed contact can span a gap.

| Overlap during integration | Pair response | Stored directions |
| --- | --- | --- |
| Positive | Evaluate | Create if absent, otherwise evolve |
| Exactly zero | Skip | Retain |
| Strictly between the negative break overlap and zero | Evaluate only with existing contact | Evolve if active |
| Exactly at the break overlap | Skip | Retain |
| Below the break overlap | Skip | Clear an active pair to NaNs |

An initially detached pair cannot acquire adhesion by approaching through
the gap alone. This is a useful distinction from the vdW model.

### Radius, force and energy

For an engaged pair, `interactions/jkr_normal.hpp` takes real cube roots.

@f[
 Q=\sqrt{\alpha^2/4+(4R/3)^3\delta^3},\qquad
 \lambda=\sqrt[3]{\alpha/2+Q}+\sqrt[3]{\alpha/2-Q}.
@f]
@f[
 a=\frac12\left(\sqrt{\alpha/\lambda}
 +\sqrt{2\sqrt{\alpha\lambda}-\lambda^2}\right).
@f]

Let @f$v_d=(\mathbf v_B-\mathbf v_A)\cdot\mathbf e@f$ be positive on
separation. The signed load is positive for repulsion.

@f[
 F_J=\frac{4E_*a^3}{3R}
 -4\sqrt{\frac{\pi E_*\Gamma}{2}}\,a^{3/2}
 -2\zeta\sqrt{2m_* E_* a}\,v_d,\qquad
 \mathbf F_{J,A}=F_J\mathbf n .
@f]

Initialization uses @f$\zeta=0@f$ and integration uses @f$\zeta=0.0132@f$.
Damping opposes normal motion. The recorded normal term excludes damping
and uses the following coefficients directly from `jkr::potential`.

@f[
 U_J=\frac{8E_*a^5}{15R^2}
 -\frac{8\sqrt{\pi\Gamma E_*}\,a^{7/2}}{3R}
 +2\pi\Gamma a^2 .
@f]

## Wada tangential response {#decco_math_wada}

`interactions/wada_tangential.hpp` stores two unit directions in particle
body frames. Rotate them into world coordinates as @f$\mathbf p_A@f$ and
@f$\mathbf p_B@f$. New contacts start at @f$-\mathbf n,\mathbf n@f$,
respectively, giving zero initial sliding and rolling displacements.

### Sliding

Compute the offset, its tangent-plane projection and the sliding limit.

@f[
 \mathbf o=r_A\mathbf p_A-r_B\mathbf p_B+S\mathbf n,\qquad
 \mathbf s=\mathbf o-(\mathbf o\cdot\mathbf n)\mathbf n .
@f]
@f[
 k_s=8a_0G_*,\qquad s_c=\frac{Ga_0}{16\pi G_*}.
@f]

During integration apply the direction correction below if the length
exceeds @f$s_c@f$. Use the limited displacement and updated directions
for the torques. The force factor retains the original offset.

@f[
 \mathbf F_{s,A}=-k_s\mathbf s\frac{S-\mathbf o\cdot\mathbf n}{d},
 \qquad \mathbf F_{s,B}=-\mathbf F_{s,A}.
@f]
@f[
 \vec\tau_{s,A}=-r_Ak_s\mathbf p_A\times\mathbf s,\qquad
 \vec\tau_{s,B}=r_Bk_s\mathbf p_B\times\mathbf s .
@f]

### Rolling and the shared direction correction

Rolling uses the directions left by sliding. The integration path
recomputes @f$R=r_A r_B/S@f$ for displacement and uses stored `reducedR`
for torque. The limit is in cm.

@f[
 \vec\xi=R(\mathbf p_A+\mathbf p_B),\qquad
 k_r=12\pi\Gamma,\qquad \xi_c=2\times10^{-8}\ {\mathrm{cm}}.
@f]

For either displacement @f$\mathbf y@f$ with length @f$L>y_c@f$,
`limit` removes the excess during integration. For each particle define

@f[
 \mathbf b=(1-y_c/L)\mathbf y,\quad
 \theta_i=\arccos(\mathbf p_i\cdot\mathbf b/|\mathbf b|),\quad
 \mathbf t_i=\mathbf p_i-\frac{\mathbf b}{2r_i}(1+\cot^2\theta_i).
@f]

Store @f$\mathbf p_i=\mathbf t_i/|\mathbf t_i|@f$ back in the local frame
and use @f$\mathbf y\leftarrow y_c\mathbf y/L@f$ for the current term.
Initialization skips the sliding limit and treats excessive rolling as
an error. After limiting, rolling contributes only the torques

@f[
 \vec\tau_{r,i}=-R k_r\mathbf p_i\times\vec\xi .
@f]

The rolling correction does not recompute the earlier sliding terms.

### Twisting and recorded energy

Twist uses the current step increment. No accumulated twist angle is
restored from earlier steps. Form the vector in radians and cap its
magnitude at @f$1/(16\pi)@f$ while preserving direction.

@f[
 \vec\phi=[(\vec\omega_A-\vec\omega_B)
 \cdot\mathbf n]\Delta t\,\mathbf n,\qquad k_t=\frac{16}{3}Ga_0^3 .
@f]
@f[
 \vec\tau_{t,A}=-k_t\vec\phi,\qquad
 \vec\tau_{t,B}=-\vec\tau_{t,A}.
@f]

Sum sliding, rolling and twisting torques for each particle. With the
limited displacements, the recorded pair energy is

@f[
 U_{\mathrm{pair}}=\frac12 k_s|\mathbf s|^2+\frac12 k_r|\vec\xi|^2
 +\frac12 k_t|\vec\phi|^2+U_J .
@f]

Initialization omits twist entirely. Energy uses the retained displacements
and does not include a running total of energy lost at the limits.

## Timestep and collision speed {#decco_math_dt}

For the integration sequence, save stride and step-count rounding, see
@ref decco_integration_guide.

### Linear calibration

In `simulation_config.cpp` and `timestep_control.cpp`, let @f$f@f$ be
`maxOverlap`, @f$C@f$ be `kConsts`, and @f$\rho@f$ be the configured
density. A positive custom calibration speed takes precedence. Otherwise
use the larger of the fastest particle speed and the collapse estimate.
The automatic path recalibrates when this speed drops below `v_max_prev`.
Dry contact sets the collapse estimate to zero and substitutes 1 cm/s
for a stationary group during calibration only.

@f[
 k_{\mathrm{in}}=C\frac{4\pi\rho}{3 f^2}r_{\max}v^2,\qquad
 K=\max\left(k_{\mathrm{in}},\frac{F_{H,\max}}{f r_{\min}}\right),\qquad
 \Delta t=0.01\sqrt{\frac{4\pi\rho r_{\min}^3}{3K}} .
@f]

Use @f$F_{H,\max}=0@f$ for dry contact. Otherwise evaluate the attraction
for the largest and smallest radii at the gap floor. The calibration uses
the full loading stiffness even though the force law contains a half.

The legacy collapse estimate approximates a fall over
@f$L=R_{\mathrm{init}}-h_{\min}@f$. Here the initial radius is the stage value `initial_radius`. Starting at rest and @f$x=0@f$,
use the vdW magnitude with gap @f$L-x@f$ in the denominators but a fixed
@f$r_{\min}+r_{\max}+h_{\min}@f$ in the numerator in place of @f$z@f$.
Update speed first, then distance, using the smallest particle mass.

@f[
 v\leftarrow v+F_{\mathrm{fall}}\Delta t_f/m_{\min},\qquad
 x\leftarrow x+v\Delta t_f .
@f]

The trial step starts at 0.1 s. Stop at @f$x\ge L@f$ and retry from rest
with half the trial step if @f$x>2L@f$. The 10,000-update budget spans
retries. Exhausting it yields 1 cm/s.

### Wada calibration

Wada uses pair slot zero and the mass of particle zero. Its timestep
does not depend on the collapse estimate or custom speed.

@f[
 \delta_0=\frac{a_0^2}{3R},\qquad
 \delta_c=(9/16)^{1/3}\delta_0,\qquad F_c=3\pi\Gamma R,\qquad
 \Delta t=0.014\sqrt{\frac{m_0\delta_c}{F_c}} .
@f]

The positive scale @f$\delta_c@f$ here belongs to timestep selection.
Use the signed @f$\delta_b@f$ in the contact-lifetime test.

### Collision speed from eta

Positive `eta` requires vdW and takes precedence over temperature.
For projectile and target masses @f$m_p,m_t@f$, `collision_setup.cpp`
uses the following expressions, including the mass ratio as implemented.

@f[
 U=U_p+U_t+U_{pt},\qquad
 v_p=\sqrt{\frac{2\eta|U|m_p}{m_t(m_p+m_t)}},\qquad
 v_{\mathrm{custom}}=v_p(1+m_p/m_t).
@f]

These setup energies come from `potential_energy.cpp`. Within each group,
overlapping pairs use the floor and other pairs use the actual gap, even
if smaller than the floor. For the cross term, each effective radius is
the group's radius about its center of mass plus twice its largest monomer
radius. The gap argument is the sum of the two effective radii. Substituting
the recorded frame potential can therefore give a different speed.

## Welded particles {#decco_math_weld}

See @ref decco_rigid_guide for initialization, frame changes and numerical checks.

P (3)–(6) describe the reduction in `rigid_body_dynamics.cpp`. Omit
intra-body pairs. For a body of mass @f$M@f$ and center @f$\mathbf X@f$,
sum the external particle contributions in the world frame.

@f[
 \mathbf F=\sum_i\mathbf F_i,\quad \mathbf a=\mathbf F/M,\quad
 \vec\tau=\sum_i[(\mathbf x_i-\mathbf X)\times\mathbf F_i+
 \vec\tau_i].
@f]

The second term retains the particle friction torques. Rotate torque
and spin into the body frame, where the inertia tensor is fixed.

@f[
 \vec\alpha_b=\mathbf I_b^{-1}
 [\vec\tau_b-\vec\omega_b\times
 (\mathbf I_b\vec\omega_b)] .
@f]

Rotate angular acceleration back into the world frame. The gyroscopic
term can produce angular acceleration even when external torque vanishes.
Welding is available for both linear variants.
