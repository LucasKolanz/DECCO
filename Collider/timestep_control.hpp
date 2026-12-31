/**
 * @file timestep_control.hpp
 * @brief Calibrate the physical step, spring coefficients and recording schedule.
 * @ingroup decco_integration
 * @see @ref decco_integration_guide
 */
#pragma once

class Ball_group;

/// @brief Calibrate the physical step, spring coefficients and recording schedule.
/// @ingroup decco_integration
namespace timestep_control {
/**
 * @brief Select the integration interval and refresh the step bound and save stride.
 * @param[in,out] state Prepared stage with physical properties and timing requests.
 * @param[in] Step Zero at stage setup. A nonzero value indexes the remaining schedule.
 * @param[in] customSpeed Positive linear calibration override [cm/s]. Wada ignores it.
 * @pre For rescheduling, Step must lie between zero and the old exclusive bound.
 * @details Automatic linear calibration updates stiffness only for a lower reference
 * speed. The schedule is refreshed even if dt is unchanged. This function does not
 * inspect dynamicTime or advance the simulation clock.
 * @see @ref decco_schedule
 */
void calibrate_dt(Ball_group& state, int Step, const double& customSpeed);

/**
 * @brief Update dt and derived group properties without rescheduling output.
 * @param[in,out] state Prepared group with cached radius extrema and material settings.
 * @param[in] velocity Reference speed [cm/s] for the linear stiffness calculation.
 * @pre Linear contact requires a positive speed. Wada requires an initialized first pair.
 * @details Wada uses particle zero and pair slot zero. Linear contact updates both
 * loading and unloading stiffnesses. Call calibrate_dt() to update steps and skip.
 * @see @ref decco_math_dt
 */
void updateDTK(Ball_group& state, const double& velocity);

/**
 * @brief Set the collapse speed estimate in cm/s, or zero for dry linear contact.
 * @param[in,out] state Group with cached size extrema and an initial radius.
 * @pre The fall calculation requires a positive minimum mass, valid radii and
 * initial_radius at least as large as the minimum effective gap.
 * @details After 10,000 trial updates the fall calculation falls back to 1 cm/s.
 */
void calc_v_collapse(Ball_group& state);

/**
 * @brief Scan translational particle speeds before applying calibration floors.
 * @param[in,out] state Group whose v_max cache is overwritten.
 * @return Largest velocity norm [cm/s], or zero for no particles.
 * @details Positive soc suppresses the low-speed warning. All particles participate.
 */
[[nodiscard]] double getVelMax(Ball_group& state);
}
