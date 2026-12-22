#pragma once

#include "../external/json/single_include/nlohmann/json.hpp"
#include <string>

namespace json_io {

// Read input.json from a directory. An empty path uses the working directory.
nlohmann::json read_input(const std::string& directory);

// Missing keys leave the caller's default unchanged.
template <typename T>
void set_attribute(const nlohmann::json& input, const std::string& key, T& value)
{
    const auto found = input.find(key);
    if (found != input.end()) value = *found;
}

} // namespace json_io
