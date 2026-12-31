# CPU integration and timestep control {#decco_integration_guide}

A simulation has three related clocks. The timestep `dt` sets the physical
interval between force evaluations. The stride `skip` selects regular
saves. The output schema determines which timestamps reach the file.
When the final timestamp looks short, check the update count and the save
cadence separately.

See @ref decco_integration for the API, @ref decco_math_dt for the force
scales used to choose `dt` and @ref decco_startup_guide for the point where
each simulation mode calibrates its stage. This page describes the CPU
runner. The OpenACC loop has a separate implementation.

## Follow one update

At the start of update @f$n+1@f$, the state contains positions, velocities,
spins and accelerations at step @f$n@f$. Fresh stages obtain accelerations
from initialization. Continuations restore the previous committed state.
For a step of length @f$h@f$ in seconds, the velocity Verlet sequence is

@dot
digraph update {
 graph [bgcolor="transparent", nodesep=0.2, ranksep=0.32, pad=0.1];
 node [shape=box, style="rounded,filled", fillcolor="#eef5fc", color="#416785", fontname="Helvetica", fontsize=11, margin="0.14,0.08"];
 edge [color="#415975", fontname="Helvetica", fontsize=10, arrowsize=0.65];
 predict [label="First half kick\nCompute velh and wh"];
 drift [label="Advance geometry for one dt\nClear acc and aacc"];
 force [label="Evaluate pairs at the new positions\nUse incoming vel and w", fillcolor="#fff1ce"];
 reduce [label="Combine particle contributions"];
 bodies [label="Reduce loads to rigid bodies"];
 finish [label="Second half kick\nUpdate vel and w", fillcolor="#dbf1ec"];
 save [label="Record a requested frame"];
 predict -> drift -> force -> reduce;
 reduce -> bodies [label="welded"];
 reduce -> finish [label="free particles"];
 bodies -> finish;
 finish -> save [label="save due"];
}
@enddot

### First half kick and drift

For a free monomer, let @f$\mathbf a@f$ and @f$\vec\alpha@f$ denote
linear and angular acceleration. The predictor writes `velh` and `wh`.

@f[
 \mathbf v_{n+1/2}=\mathbf v_n+\frac{h}{2}\mathbf a_n,\qquad
 \vec\omega_{n+1/2}=\vec\omega_n+\frac{h}{2}\vec\alpha_n .
@f]
@f[
 \mathbf x_{n+1}=\mathbf x_n+h\mathbf v_{n+1/2}.
@f]

The predictor then clears `acc` and `aacc` for the new force evaluation.
Inspect them **before** the predictor to see the previous accelerations
or **after** the force pass to see the new ones. Zero values between
those calls are expected.

### Force evaluation and second half kick

`pair_interactions::apply` reads the advanced positions but still receives
`vel` and `w` from step @f$n@f$. This matters for friction, normal damping
and twist. Replacing those arguments with the half-step arrays would
change the force calculation. Integrating a step without a save still
updates contact history.

After summing contributions and completing any rank reductions, use the
newly computed accelerations, denoted by hats, for the final update.

@f[
 \mathbf v_{n+1}=\mathbf v_{n+1/2}+\frac{h}{2}\widehat{\mathbf a}_{n+1},
 \qquad
 \vec\omega_{n+1}=\vec\omega_{n+1/2}+\frac{h}{2}\widehat{\vec\alpha}_{n+1}.
@f]

The final kick leaves positions unchanged. Keep the new accelerations for
the next predictor. `motion_integration::advance_velocities` performs no
recording. Its `Ball_group::full_step_updates` caller also collects
particle diagnostics on requested rank-zero saves.

| CPU path | Where to follow the update | Distinct behavior |
| --- | --- | --- |
| Linear, free | `simulation_runner.cpp` and `motion_integration.cpp` | Each monomer receives both kicks. Attraction is selected at compile time. |
| Linear, welded | `motion_integration.cpp` and `rigid_body_state.cpp` | Advance each body, rotate its fixed offsets and reconstruct monomer motion. Reduce particle loads to the bodies before the final kick. See @ref decco_rigid_guide. |
| Wada | `Ball_group::sim_one_step_JKR` in `ball_group.cpp` | Advance each orientation with the body-frame half-step spin before evaluating history. Complete the velocity update for every particle, including index zero. |

For a welded particle at world offset @f$\vec\rho@f$ from the
body center, the velocity is the center velocity plus
@f$\vec\omega\times\vec\rho@f$. Use half-step body velocities
during prediction and completed body velocities afterward. See
@ref decco_math_weld for the body torque and gyroscopic term.

### Worked check of the array contents

The first particle in `VerificationTesting/test_motion_integration.cpp`
uses @f$h=0.5@f$ s. Follow only its x components. The fixture supplies the
new accelerations directly so the integration can be tested independently
of the contact law.

| Quantity | Initial | After prediction | After force assignment | After completion |
| --- | --- | --- | --- | --- |
| Position [cm] | 1 | 2.5 | 2.5 | 2.5 |
| Full velocity [cm/s] | 2 | 2 | 2 | 2.5 |
| Half velocity [cm/s] | Unused | 3 | 3 | 3 |
| Acceleration [cm/s²] | 4 | 0 | -2 | -2 |
| Full spin [rad/s] | 0.2 | 0.2 | 0.2 | 0.3 |
| Half spin [rad/s] | Unused | 0.4 | 0.4 | 0.4 |
| Angular acceleration [rad/s²] | 0.8 | 0 | -0.4 | -0.4 |

The first kick adds 1 cm/s. Drifting at 3 cm/s adds 1.5 cm. The second
kick subtracts 0.5 cm/s. A velocity of 3 cm/s in the saved frame would
indicate that the half-step value was recorded too early.

## How the stage chooses dt

`timestep_control::updateDTK` changes the physical step and refreshes
derived group properties. `calibrate_dt` also rebuilds the schedule.
The choice below applies each time the caller requests calibration.

| Selection | Physical scale and update policy |
| --- | --- |
| Linear with positive `customSpeed` | Recompute both stiffnesses and `dt` from the supplied calibration speed. This call does not kick the particles. |
| Linear with automatic speed | Take the larger of the fastest particle speed and the collapse estimate. A stationary dry group uses 1 cm/s for calibration. Recompute only if the reference is below `v_max_prev`. |
| Wada | Use the mass at particle index zero and critical contact scales at pair slot zero. The speed argument is ignored. The stage needs a valid first pair. |

The automatic scan uses translational speed norms and includes all
particles. Dry linear contact sets the collapse estimate to zero.
For linear contact in the elastic regime, doubling the calibration speed
quadruples the loading stiffness and halves the step with other inputs
fixed. In the vdW-dominated regime the attraction can set the step instead.

**Does `dynamicTime` turn on adaptive stepping?** The current CPU loop
does not call the calibration helper between updates. It parses and
checkpoints this flag for compatibility. A new growth stage can still
have a different step because it is calibrated separately. A positive
input `dt` can also be overwritten during initialization. Check the
mode-specific ordering in @ref decco_startup_guide.

## Decode the schedule {#decco_schedule}

### Fresh stage

For nonnegative requested duration @f$T@f$ and positive finite @f$h@f$,
the initial calibration stores the exclusive upper bound

@f[
 \mathrm{steps}=\lfloor T/h\rfloor+1 .
@f]

With `start_step = 1`, the runner executes updates 1 through `steps - 1`.
The initial state is step zero. The final update therefore occurs at
@f$h\lfloor T/h\rfloor@f$ relative to the start, up to floating-point
effects. The extra one accounts for the exclusive bound. If the duration
is shorter than one step, the loop executes no updates. For a resumed
v2 stage, the next update is the committed step plus one.

### Regular saves and the final frame

See @ref decco_execution_guide for the distinction between a requested frame and a committed restart.

Let @f$D@f$ be `timeResolution` in seconds. The implementation uses

- `floor(D / dt)` when `D / dt > 1`.
- `floor(1 second / dt)` otherwise, **including equality**.

The second branch can yield a very large stride for dust simulations.
For example, at `dt = 1e-6` s, requesting `timeResolution = 1e-6` s
selects a million steps between regular saves. Check the computed `skip`
before launching a long job. The stage safety check rejects zero for
both schemas and also rejects one for legacy. The v2 runner permits one.

| Behavior in the CPU loop | Legacy | v2 |
| --- | --- | --- |
| Clock | Add `dt * skip` at regular boundaries only | Add `dt` after each update |
| Fresh initial output | Handled by legacy initialization | Runner records step zero |
| Regular output | Step divisible by `skip` | Step divisible by `skip` |
| Last update between regular saves | No forced save in normal mode | Always requested |
| Debug mode | Save every update, with repeated timestamps between boundaries | Save every update with the advancing clock |

The legacy completion message prints `steps * dt`. For a fresh run this
counts one interval more than the number of updates. Use the actual
update indices to reconstruct elapsed integration time. For v2, buffering
can delay publication without changing which frames are selected.

### Example with an incomplete final interval

Take `dt = 0.125` s, `simTimeSeconds = 1.3125` s and
`timeResolution = 0.4375` s. These numbers are exactly representable in
binary. The resulting `steps` is 11 and `skip` is 3. With debug disabled
and an initial time of zero, the stage advances ten times.

| Step | Time of integrated state [s] | Regular save | v2 frame index |
| --- | --- | --- | --- |
| 0 | 0 | Initial state | 0 |
| 3 | 0.375 | Yes | 1 |
| 6 | 0.750 | Yes | 2 |
| 9 | 1.125 | Yes | 3 |
| 10 | 1.250 | No | 4 |

The last regular save is at 1.125 s. The final v2 frame at 1.250 s
is 0.0625 s short of the requested duration. This difference follows
from initial scheduling. It does not by itself indicate a failed run.

### Explicit rescheduling

A direct call with a nonzero `Step` and positive previous timestep uses
the old exclusive bound @f$S@f$ and the supplied index @f$j@f$.

@f[
 S_{\mathrm{new}}=j+\left\lceil
 \frac{h_{\mathrm{old}}}{h_{\mathrm{new}}}(S-j)
 \right\rceil .
@f]

For `S = 9`, `j = 4` and a timestep ratio of 0.5, the result is
`4 + ceil(2.5) = 7`. Rounding happens after multiplying by the remaining
count. The unit tests exercise this branch directly. This ceiling rule
is separate from the fresh-stage floor rule.

## Check stability and convergence

Use a dry, frictionless, head-on pair to isolate the normal mode. On a
single fixed stiffness branch the implemented load is @f$k\delta/2@f$.
For reduced mass @f$\mu=m_A m_B/(m_A+m_B)@f$, the overlap then obeys

@f[
 \ddot{\delta}=-\Omega^2\delta,\qquad \Omega^2=\frac{k}{2\mu}.
@f]

Eliminating velocity between successive Verlet steps gives

@f[
 \delta_{n+1}=(2-h^2\Omega^2)\delta_n-\delta_{n-1}.
@f]

The two characteristic roots are distinct and on the unit circle for
@f$0<h\Omega<2@f$. This bound applies only to that linear oscillator.
At the endpoint the roots coincide. A stable step can still be too
coarse to measure the peak overlap or the separation time. Adhesion,
history switches, damping, friction and rigid rotations need their own
convergence checks.

1. Fix the starting state, model coefficients and contact history. In a
   test harness calibrate once, then use copies with steps `h`, `h/2`
   and `h/4`. Recompute the exclusive bound and save stride for each copy.
   Verify that the runner uses the intended `dt`. Changing `v_custom` can
   change stiffness and confound the comparison.
2. Compare at common physical times. For the dry pair, measure maximum
   compression, relative rebound speed and momentum drift. For Wada,
   also track first engagement, separation and retained directions.
3. For a smooth position-only problem, second-order convergence predicts
   a factor of about four between successive differences as the step
   halves. Do not assume that ratio across contact events or for the
   velocity-dependent terms evaluated with incoming velocities.
4. Hold `dt` fixed and change only the save stride. Compare states at
   shared times. A missed peak can be a sampling effect even when the
   integration is unchanged.

## Focused verification

Run the following from the repository root.

```bash
make -C Collider check-motion-integration check-timestep-control check-cpu-step
make -C Collider check-simulation-runner check-step-recording check-stage-io
make -C Collider check-rigid-body check-rigid-dynamics check-restart
```

The motion fixture checks both half kicks and welded reconstruction.
The timestep fixture checks rescheduling, the cadence fallback and dry
rebound. Stage I/O compares fresh and resumed trajectories. See
@ref decco_data_guide for the output lifecycle and @ref decco_jkr_followups
for the separate contact-model investigations.
