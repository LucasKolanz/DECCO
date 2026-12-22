#pragma once

#include <cstddef>
#include <string>

class vec3;

namespace formatting {

// Precision counts digits after the decimal point. File prefixes use 15.
std::string scientific(double value, int precision = 15);
std::string scientific(const vec3& value, int precision = 15);

// Preserve the character-based prefixes used in existing simulation names.
std::string decimal_prefix(double value, std::size_t characters);

// Print a centered heading on stderr.
void title_bar(const std::string& title);

} // namespace formatting
