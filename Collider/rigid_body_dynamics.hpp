#pragma once

class Ball_group;

/// Convert monomer state/forces to the state used by the rigid-body integrator.
/// Requires valid contiguous group IDs and allocated rigid storage. No ownership
/// is transferred. Monomer arrays are read; state.rigid is updated.
namespace rigid_body_dynamics {
/// Initialize group frames, offsets, masses, inertia tensors and velocities.
void init_weld_vectors(Ball_group& state);
void set_group_masses(Ball_group& state);
void calc_offsets_coms(Ball_group& state);
void group_vel_from_monomer(Ball_group& state);
void group_w_from_monomer(Ball_group& state);
/// Reduce forces and orbital/intrinsic torques, including the gyroscopic term.
/// use_half_step selects the existing angular-velocity predictor; false uses w.
void group_accs_from_monomer(Ball_group& state, int step, bool use_half_step);
}
