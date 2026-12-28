/**
 * @file formatting.cpp
 * @brief Formats numbers in scientific notation using a temporary string stream.
 * @details The temporary stream keeps precision and notation settings local
 *          to the function, leaving the caller's output streams unchanged.
 *          Name fragments take a fixed number of characters from decimal
 *          text, including the sign and decimal point.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#include "formatting.hpp"
#include "vec3.hpp"

#include <iomanip>
#include <iostream>
#include <sstream>

namespace formatting {

std::string scientific(double value, int precision)
{
    std::ostringstream out;
    out << std::scientific << std::setprecision(precision) << value;
    return out.str();
}

std::string scientific(const vec3& value, int precision)
{
    std::ostringstream out;
    out << std::scientific << std::setprecision(precision)
        << value.x << ',' << value.y << ',' << value.z;
    return out.str();
}

std::string decimal_prefix(double value, std::size_t characters)
{
    // Existing output names depend on substring length, including punctuation.
    return std::to_string(value).substr(0, characters);
}

void title_bar(const std::string& title)
{
    constexpr std::size_t width = 62;
    const auto padding = title.size() < width ? (width - title.size()) / 2 : 0;
    const std::string edge(padding, '=');
    std::cerr << '\n' << edge << ' ' << title << ' ' << edge << "\n\n";
}

} // namespace formatting
