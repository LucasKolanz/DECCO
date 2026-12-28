/**
 * @file formatting.hpp
 * @brief Scientific notation, simulation name fragments and terminal headings.
 * @details Use these helpers for diagnostic text, terminal headings and simulation name
 * fragments. The data writers choose the precision required to reload saved values. A shortened
 * name fragment cannot recover the original number.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#pragma once

#include <cstddef>
#include <string>

class vec3;

/// @brief Scientific notation, simulation name fragments and terminal headings.
/// @ingroup decco_utilities
namespace formatting {

/**
 * @brief Formats a scalar.
 * @param[in] value Scalar to format.
 * @param[in] precision Digits after the decimal point. File prefixes default to 15.
 * @return The scalar in scientific notation.
 */
std::string scientific(double value, int precision = 15);
/**
 * @brief Formats a Cartesian vector.
 * @param[in] value Vector in Cartesian order.
 * @param[in] precision Digits after the decimal point. File prefixes default to 15.
 * @return Three comma-separated scientific values in x, y, z order.
 */
std::string scientific(const vec3& value, int precision = 15);

/**
 * @brief Extracts the leading characters of a decimal value for a filename.
 * @param[in] value Number converted with std::to_string.
 * @param[in] characters Maximum prefix length, including any sign and decimal point.
 * @return The requested prefix, or the entire string if shorter.
 * @note The width counts characters. For example, decimal_prefix(12.345, 4) gives "12.3".
 */
std::string decimal_prefix(double value, std::size_t characters);

/**
 * @brief Writes a heading to standard error with equal padding on each side.
 * @param[in] title Heading text. Titles of 62 bytes or more print without padding.
 */
void title_bar(const std::string& title);

} // namespace formatting
