/**
 * @file json_io.hpp
 * @brief Reading simulation input and applying optional settings. Built off of nlohmann json for c++.
 * @details Read the job input once for a configuration operation, then apply optional keys to
 * initialized settings. Collider chooses defaults, checks required keys and validates physical
 * ranges. The template definition stays visible to callers for type instantiation.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#pragma once

#include "../external/json/single_include/nlohmann/json.hpp"
#include <string>

/// @brief Reading simulation input and applying optional settings.
/// @ingroup decco_utilities
namespace json_io {

/**
 * @brief Parses the input.json file in a simulation directory.
 * @param[in] directory Directory with or without a trailing slash. An empty string selects the working directory.
 * @return The parsed JSON value, owned by the caller.
 * @warning An open or syntax error prints a diagnostic to standard error and exits the process.
 * @see set_attribute()
 */
nlohmann::json read_input(const std::string& directory);

/**
 * @brief Updates a setting when the input contains its key.
 * @tparam T Destination type convertible from a JSON value.
 * @param[in] input Parsed settings object.
 * @param[in] key Top-level attribute name.
 * @param[in,out] value Caller-supplied default, overwritten only when the key is present.
 * @note Conversion errors propagate to the caller. A present null value still triggers conversion.
 */
template <typename T>
void set_attribute(const nlohmann::json& input, const std::string& key, T& value)
{
    const auto found = input.find(key);
    if (found != input.end()) value = *found;
}

} // namespace json_io
