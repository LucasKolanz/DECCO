/**
 * @defgroup decco_rigid_body Welded rigid bodies
 * @ingroup decco_ball_group
 * @brief Group kinematics, mass properties and contact loads.
 * @details See @ref decco_rigid_guide for frame conventions and worked examples.
 */
/**
 * @file rigid_body_state.hpp
 * @brief Store welded geometry and advance group motion.
 * @ingroup decco_rigid_body
 * @see @ref decco_rigid_guide
 */
#pragma once

#include "../utilities/vec3.hpp"
#include "../utilities/matrix3.hpp"
#include "../utilities/rotation.hpp"
#include <cstddef>
#include <vector>

/// @ingroup decco_rigid_body
/// @brief Owns the translational, rotational, and inertial state of welded groups.
/// @details All vectors are indexed by group except offset_body, indexed by monomer.
/// Positions, velocities, and accelerations are in the world frame. Offsets
/// and inertia tensors are in the body frame; q maps body to world coordinates.
/// Copying this value copies its vectors independently of the source.
struct RigidBodyState
{
    std::vector<vec3> aacc; ///< World angular acceleration (rad/s²).
    std::vector<vec3> acc; ///< World center-of-mass acceleration (cm/s²).
    std::vector<vec3> pos; ///< World center of mass (cm).
    std::vector<vec3> velh; ///< Half-step world center velocity (cm/s).
    std::vector<vec3> vel; ///< Full-step world center velocity (cm/s).
    std::vector<rotation> q; ///< Unit quaternion mapping body vectors to world vectors.
    std::vector<vec3> wh; ///< Half-step world angular velocity (rad/s).
    std::vector<vec3> w; ///< Full-step world angular velocity (rad/s).
    std::vector<double> mass; ///< Total group mass (g).
    std::vector<vec3> offset_body; ///< Particle displacement from its group center in body axes (cm).
    std::vector<mat3> moi_body; ///< Body inertia about the center of mass (g cm²).
    std::vector<mat3> moi_inv_body; ///< Inverse body inertia (1/(g cm²)).

    /// @brief Resize storage, retaining existing entries as std::vector::resize does.
    /// @param[in] num_groups Number of group slots.
    /// @param[in] num_particles Number of particle offsets.
    /// @details This does not initialize physical masses, offsets, or inertia tensors.
    void resize(std::size_t num_groups, std::size_t num_particles);
    /// @brief Empty all vectors and release their storage.
    void release();
    /// @brief Advance group positions/orientations and reset group accelerations.
    /// @param[in] dt Full timestep in seconds.
    /// @details Callers must recompute accelerations before full_step().
    void half_step(double dt);
    /// @brief Complete group velocity updates using the recomputed accelerations.
    /// @param[in] dt Full timestep in seconds, matching half_step().
    /// @pre Group loads have been reduced at the drifted pose.
    void full_step(double dt);
    /// @brief Rotate the full-step spin momentum into world axes.
    /// @param[in] g Index of an initialized group.
    /// @return Angular momentum about the group center in g cm²/s.
    vec3 angular_momentum(std::size_t g) const;
};
