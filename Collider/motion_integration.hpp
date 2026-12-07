#pragma once
class Ball_group;

/// Particle motion and reconstruction from welded rigid bodies; owns no state.
/// Requires initialized particle arrays, and initialized rigid/group state when
/// welding is enabled. These functions do not record or accumulate diagnostics.
namespace motion_integration {
/// Compute half-step velocities, advance positions, and reset accelerations.
/// For welded groups, also advance their orientations via RigidBodyState.
void half_step_updates(Ball_group& state);
/// Complete velocities using recomputed accelerations. Welded callers must
/// reduce monomer forces to rigid-group accelerations before calling this.
void advance_velocities(Ball_group& state);
}
