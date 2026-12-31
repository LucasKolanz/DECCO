/**
 * @file rigid_body_dynamics.hpp
 * @brief Convert particle motion and contact loads to rigid-body state.
 * @ingroup decco_rigid_body
 * @see @ref decco_rigid_guide
 */
#pragma once

class Ball_group;

/// @ingroup decco_rigid_body
/// @brief Convert monomer state/forces to the state used by the rigid-body integrator.
/// @details Requires valid contiguous group IDs and allocated rigid storage. No ownership
/// is transferred. Monomer arrays are read; state.rigid is updated.
namespace rigid_body_dynamics {
/// @brief Build fresh body frames and infer rigid motion from particle momenta.
/// @param[in,out] state Allocated groups with particle positions, velocities, spins and inertias.
/// @pre Every group has positive mass and invertible inertia.
/// @details Resets orientations to identity and clears group accelerations.
void init_weld_vectors(Ball_group& state);

/// @brief Replace group masses with sums of member masses.
/// @param[in,out] state Particle masses and labels with allocated group mass slots.
/// @details Terminates if any group mass is at most 1e-50 g.
void set_group_masses(Ball_group& state);

/// @brief Recompute world centers and express particle offsets in current body axes.
/// @param[in,out] state Particle geometry and masses with initialized group orientations.
void calc_offsets_coms(Ball_group& state);

/// @brief Compute mass-weighted world velocities of the group centers.
/// @param[in,out] state Particle velocities and masses with nonempty groups.
void group_vel_from_monomer(Ball_group& state);

/// @brief Solve for world angular velocity from orbital and intrinsic momenta.
/// @param[in,out] state Particle motion and geometry with current group centers and offsets.
/// @pre Group center velocities have already been computed.
void group_w_from_monomer(Ball_group& state);

/// @brief Sum world loads and solve Euler's equation in body axes.
/// @param[in,out] state Particle accelerations and body state receiving group accelerations.
/// @param[in] step Step number for diagnostics.
/// @param[in] use_half_step True for prediction from wh, false for initialization from w.
/// @pre Particle loads include contributions from all ranks.
void group_accs_from_monomer(Ball_group& state, int step, bool use_half_step);
}
