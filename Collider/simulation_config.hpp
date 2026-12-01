#pragma once
#include <string>

struct Ball_group_attributes;

/// Input parsing for DECCO. Updates the supplied attributes in place, preserving
/// existing defaults and the legacy input format. Does not own simulation state.
namespace simulation_config {
void parse_input_file(Ball_group_attributes& attrs, std::string location);
bool get_JKR(const std::string folder);
}
