/**
 * @file simulation_workflow.hpp
 * @brief Select the job workflow, seed fresh runs and coordinate continuation.
 * @ingroup decco_simulation_setup
 * @see @ref decco_execution_guide
 */
#pragma once
#include <string>

class Ball_group;

/// @brief Select the job workflow, seed fresh runs and coordinate continuation.
/// @ingroup decco_simulation_setup
namespace simulation_workflow {
/// Optional validation callback for a newly initialized, non-custom v2 stage.
using StateCheck = void (*)(Ball_group&);

/**
 * @brief Seed the generators using a fresh read of the resolved input.
 * @param[in] directory Input directory with trailing slash, or empty for the working directory.
 * @param[in] seed_file Path to the seed log opened in append mode on rank zero.
 * @return Broadcast seed, using clock seconds when the setting is "default".
 * @details Restoring a v2 checkpoint restores generator state separately.
 */
int set_seed_from_input(const std::string& directory, const std::string& seed_file);

/**
 * @brief Dispatch a parsed job once and retain its physics through retries and growth.
 * @param[in,out] job Parsed job. The v2 workflow advances this group in place.
 * @param[in] location Original input directory used for seed resolution.
 * @details Legacy runs construct separate groups from output_folder. The v2
 * workflow searches that folder for a matching stage before fresh initialization.
 * @see @ref decco_startup_guide
 */
void run(Ball_group& job, const std::string& location);
#ifndef GPU_ENABLE
/**
 * @brief Run or continue a parsed v2 job directly on the CPU.
 * @param[in,out] state Configured group to initialize or restore.
 * @param[in] input Input directory used for a fresh seed.
 * @param[in] check Optional callback after fresh non-custom initialization.
 * @details A completed final stage can return without loading its particles.
 */
void run_v2(Ball_group& state, const std::string& input, StateCheck check = nullptr);
#endif
}
