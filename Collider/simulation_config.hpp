/**
 * @defgroup decco_simulation_setup Simulation configuration and initialization
 * @brief Resolve a job, choose its startup path and prepare its first stage.
 * @details See @ref decco_startup_guide for mode selection and restart boundaries.
 */

/**
 * @file simulation_config.hpp
 * @brief Resolve defaults and translate input into simulation settings.
 * @ingroup decco_simulation_setup
 */
#pragma once
#include "interactions/interaction_models.hpp"
#include <string>
#include "../external/json/single_include/nlohmann/json_fwd.hpp"

struct Ball_group_attributes;
class Ball_group;

/// @brief Resolve defaults and translate input into simulation settings.
/// @ingroup decco_simulation_setup
namespace simulation_config {
/**
 * @brief Resolve optional settings before interpreting the job.
 * @param[in] directory Input directory with trailing slash, or empty for the working directory.
 * @param[in] job Require explicit simulation type and output destination for a new job.
 * @return Settings with job values taking precedence and metadata removed.
 * @details The first call caches the defaults. Each call overlays the current input.json
 * at the top level. Explicit nulls survive the merge and can fail subsequent type checks.
 * @throws std::invalid_argument For a non-object input or missing required job keys.
 * @throws std::runtime_error If the shared template cannot be opened or parsed.
 * @see @ref decco_configuration_defaults
 */
nlohmann::json resolved_input(const std::string& directory, bool job = false);
/**
 * @brief Populate scalar settings and derived input scales without allocating particles.
 * @param[in,out] attrs Destination attributes. Use a fresh object for a new job.
 * @param[in] location Input directory with trailing slash, or empty for the working directory.
 * @param[in] job Enable top-level mode, target, output path and interaction checks.
 * @details A job path gains a trailing slash on output. A source aggregate can inherit
 * settings from defaults. The workflow resolves the seed separately.
 * @warning A failed parse can leave partially assigned attributes.
 * @see simulation_initialization::initialize_configured
 */
void parse_input_file(Ball_group_attributes& attrs, std::string location, bool job = false);
/**
 * @brief Check an initialized stage before running it.
 * @param[in] state Allocated particle state with calibrated settings and initial forces.
 * @pre All participating ranks enter together.
 * @warning Interaction checks can throw. Subsequent safety checks can terminate the process.
 */
void validate_state(Ball_group& state);
/**
 * @brief Read the model pair without constructing a stage.
 * @param[in] folder Directory containing input.json, including the trailing slash.
 * @return Parsed model selection. Execution and storage checks occur separately.
 */
InteractionModels get_interaction_models(const std::string folder);
}
