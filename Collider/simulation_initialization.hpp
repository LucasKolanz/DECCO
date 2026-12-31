/**
 * @file simulation_initialization.hpp
 * @brief Build a stage from generated particles or an input trajectory.
 * @ingroup decco_simulation_setup
 */
#pragma once
#include <string>
class Ball_group;

/// @brief Build a stage from generated particles or an input trajectory.
/// @ingroup decco_simulation_setup
namespace simulation_initialization {
/**
 * @brief Choose a mode for a fresh, already parsed group.
 * @param[in,out] state Configured destination for the selected initializer.
 * @param[in] path Stage directory with trailing slash.
 * @param[in] index Growth source stage, or a negative value for normal discovery.
 * @details Relaxation uses the parsed relaxIndex. The selector reads the mode from
 * state. Individual loaders can still read source files and their settings.
 * @warning Nonpositive relaxation indices produce a diagnostic and return without
 * initializing particles. An unknown mode terminates the process.
 * @see @ref decco_startup_guide
 */
void initialize_configured(Ball_group& state, const std::string& path, int index = -1);

/**
 * @brief Start relaxation from the selected ordinary trajectory.
 * @param[in,out] state Configured state with positive relax_index.
 * @param[in] path Stage directory with trailing slash.
 * @details Clear linear velocities, estimate collapse speed and calibrate a negative
 * dt before centering and computing initial forces. Legacy restart can exit early.
 */
void relaxInit(Ball_group& state, const std::string path);

/**
 * @brief Prepare a two-aggregate collision through initial force evaluation.
 * @param[in,out] state Job with projectile and target filenames and collision settings.
 * @param[in] path Job directory forwarded to the two-cluster helper.
 * @post On success start_index equals the combined particle count.
 */
void colliderInit(Ball_group& state, const std::string path);

/**
 * @brief Generate a growth seed or load an existing aggregate.
 * @param[in,out] state Configured BPCA, BCCA or BAPA group.
 * @param[in] path Stage directory with trailing slash.
 * @param[in] index Nonnegative source stage or a negative value for automatic selection.
 * @warning Automatic legacy discovery can remove incomplete output or exit on completion.
 * @details A negative index in v2 initializes fresh particles. The v2 workflow handles
 * checkpoint continuation before entering this function.
 */
void aggregationInit(Ball_group& state, const std::string path, const int index);

/**
 * @brief Create the fixed three-particle example and calibrate at 1.75 cm/s.
 * @param[in,out] state Destination with density, model and welding settings.
 */
void customInit(Ball_group& state);

/**
 * @brief Translate multi-particle positions to their center of mass and evaluate forces.
 * @param[in,out] state Prepared particles with masses, geometry and model storage.
 * @details Single particles also receive force initialization. Existing diagnostic
 * totals are accumulated, so repeated calls can double count them.
 */
void simInit_cond_and_center(Ball_group& state);

/**
 * @brief Load, position and merge a target and projectile for a new collision.
 * @param[in,out] state Configured destination. The target occupies the first particle slots.
 * @param[in] path Job directory retained for the interface. Source paths come from the names.
 * @param[in] projectileName Trajectory path including the projectile directory.
 * @param[in] targetName Trajectory path including the target directory.
 * @details Reset source velocities and spins before placement. The caller calibrates
 * the merged stage and evaluates initial forces.
 */
void sim_init_two_cluster(Ball_group& state, const std::string& path,
                          const std::string& projectileName,
                          const std::string& targetName);
}
