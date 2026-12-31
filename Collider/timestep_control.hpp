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
/// Store zero v_collapse for dry linear contact. Other selections retain
/// the legacy vdW fall estimate with the following preconditions.
/// Requires at least one particle with positive mass, valid radii/material data,
/// and initial_radius >= h_min. Retains the 10,000-iteration fallback to 1 cm/s.
void calc_v_collapse(Ball_group& state);
/// Recompute, store, and return v_max from all particle velocity magnitudes.
/// Positive soc does not currently filter particles; it suppresses the low-speed
/// warning. Does not include rotational speed or the collapse-speed estimate.
[[nodiscard]] double getVelMax(Ball_group& state);
}
