#pragma once

class Ball_group;

/// Timestep/stiffness selection and scheduling updates for an initialized state.
/// Retains existing arithmetic, thresholds, and update order; owns no state.
namespace timestep_control {
/// Calibrate dt and update steps/skip. A positive customSpeed overrides measured
/// speed outside JKR. JKR uses its critical-contact rule regardless of customSpeed.
/// Caller decides when calibration is appropriate (including dynamicTime policy).
void calibrate_dt(Ball_group& state, int Step, const double& customSpeed);
/// Update dt (and non-JKR stiffness) using existing model criteria, then refresh
/// derived group properties. Requires valid radii/material data; JKR additionally
/// requires initialized pair data at index zero.
void updateDTK(Ball_group& state, const double& velocity);
}
