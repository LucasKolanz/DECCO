#pragma once
#include "interactions/interaction_models.hpp"
#include <string>
#include "../external/json/single_include/nlohmann/json_fwd.hpp"

struct Ball_group_attributes;
class Ball_group;

/// Resolve job settings separately from particle allocation and derived state.
namespace simulation_config {
/**
 * @brief Resolve optional settings before interpreting the job.
 * @param[in] directory Directory containing input.json.
 * @param[in] job Require explicit simulation type and output destination for a new job.
 * @return Settings with job values taking precedence and metadata removed.
 * @throws std::invalid_argument For an invalid job object or missing required keys.
 */
nlohmann::json resolved_input(const std::string& directory, bool job = false);
/// Apply resolved settings without replacing allocated particle storage.
void parse_input_file(Ball_group_attributes& attrs, std::string location, bool job = false);
/// Validate the initialized particle arrays and derived physics parameters.
void validate_state(Ball_group& state);
InteractionModels get_interaction_models(const std::string folder);
}
