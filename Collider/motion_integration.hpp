/**
 * @defgroup decco_integration Numerical integration and timestep control
 * @brief Advance particle state and schedule CPU updates and saves.
 * @details See @ref decco_integration_guide for equations, array lifetimes and stability checks.
 */

/**
 * @file motion_integration.hpp
 * @brief Predict particle positions and complete velocities for the linear CPU path.
 * @ingroup decco_integration
 * @see @ref decco_integration_guide
 */
#pragma once
class Ball_group;

/// @brief Predict particle positions and complete velocities for the linear CPU path.
/// @ingroup decco_integration
namespace motion_integration {
/**
 * @brief Take the first half kick, drift through dt and clear particle accelerations.
 * @param[in,out] state Initialized group with current forces and positive dt in seconds.
 * @pre Welded bodies have valid group IDs, orientations and body-frame offsets.
 * @post Positions, velh and wh are ready for the force pass. Full velocities and spins
 * still hold their incoming values. Welded particle positions follow the updated bodies.
 * @see advance_velocities()
 */
void half_step_updates(Ball_group& state);

/**
 * @brief Finish the second half kick without changing the clock or recording a frame.
 * @param[in,out] state Group holding half-step velocities and updated accelerations.
 * @pre Use the same dt as the predictor. Finish rank reductions and, for welded
 * motion, reduce the particle loads to body accelerations before calling.
 * @post Full velocities and spins are updated. Positions and accelerations are retained.
 */
void advance_velocities(Ball_group& state);
}
