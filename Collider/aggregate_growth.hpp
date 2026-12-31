/**
 * @file aggregate_growth.hpp
 * @brief Select a growth projectile and assemble the next candidate stage.
 * @ingroup decco_collision_setup
 */
#ifndef DECCO_AGGREGATE_GROWTH_HPP
#define DECCO_AGGREGATE_GROWTH_HPP

#include "ball_group.hpp"

/// @brief Select a growth projectile and assemble the next candidate stage.
/// @ingroup decco_collision_setup
namespace aggregate_growth {
/**
 * @brief Check the requested projectile size before starting BAPA growth.
 * @param[in] attrs Parsed growth settings.
 * @throws std::invalid_argument If fixed M is one. Use BPCA for monomer growth.
 */
void validate_bapa_size(const Ball_group_attributes& attrs);

/**
 * @brief Resolve numeric directory suffixes in a projectile path.
 * @param[in] folder Existing path or template with brace-delimited placeholders.
 * @return An existing path with the supplied separators preserved.
 * @throws std::invalid_argument If an opening brace lacks a closing brace.
 * @throws std::runtime_error If no path is found within the search budget.
 */
std::string get_rand_projectile_folder(const std::string& folder);

/**
 * @brief Poll for the source stage completion marker at ten-second intervals.
 * @param[in] projectile_folder Projectile directory ending in a slash.
 * @param[in] index Stage number used before _checkpoint.txt.
 * @param[in] max_wait_time Wait threshold in seconds.
 * @warning Reaching the threshold can terminate the process. This checks the marker only.
 */
void wait_for_projectile(const std::string projectile_folder, const int index, const double max_wait_time);

/**
 * @brief Generate one monomer using settings from the target output directory.
 * @param[in,out] target Prepared target whose collision speed and velocities can change.
 * @return Positioned monomer with the target interaction selection.
 */
Ball_group make_bpca_projectile(Ball_group& target);

/**
 * @brief Prepare a projectile with the target particle count.
 * @param[in,out] target Prepared target whose collision speed and velocities can change.
 * @param[in] symmetric Copy the target if true, otherwise wait for a matching external stage.
 * @return Centered, then positioned projectile with assigned group IDs.
 */
Ball_group make_bcca_projectile(Ball_group& target, const bool symmetric);

/**
 * @brief Select a fixed or sampled particle count and prepare the projectile.
 * @param[in,out] target Prepared target whose collision speed and velocities can change.
 * @return Generated or imported projectile after collision placement.
 * @throws std::invalid_argument For fixed M=1. A monomer sampled from a mixed range
 * uses the BPCA placement once.
 */
Ball_group make_bapa_projectile(Ball_group& target);

/**
 * @brief Build a candidate from the target followed by the projectile.
 * @param[in,out] target Target centered and given a velocity increment during placement.
 * @param[in] simtype Growth mode matching the configured target.
 * @return Independently owned, centered group with initial forces and a calibrated step.
 * @details Production callers pass the selected tag. The two-argument overload dispatches locally.
 * @see @ref decco_collision_guide
 */
Ball_group append_projectile(Ball_group& target, const simType simtype);

/**
 * @brief Build a candidate from the target followed by the projectile.
 * @tparam Physics Job tag matching the target contact and attraction models.
 * @param[in,out] target Target centered and given a velocity increment during placement.
 * @param[in] simtype Growth mode matching the configured target.
 * @return Independently owned, centered group with initial forces and a calibrated step.
 * @details Production callers pass the selected tag. The two-argument overload dispatches locally.
 * @see @ref decco_collision_guide
 */
template<class Physics>
Ball_group append_projectile(Physics, Ball_group& target, const simType simtype);
}

#endif
