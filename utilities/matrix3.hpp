/**
 * @file matrix3.hpp
 * @brief Operations on three-row Cartesian matrices.
 * @details Rigid-body dynamics uses these routines to map body angular velocity to angular
 * momentum and torque to angular acceleration. Each vec3 stores one matrix row. Express operands
 * in the same frame.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#pragma once

#include "vec3.hpp"
#include <array>

/// @brief Stores three row vectors in restart order. Access elements as A[row][column].
using mat3 = std::array<vec3, 3>;

/// @brief Operations on three-row Cartesian matrices.
/// @ingroup decco_utilities
namespace matrix3 {

/**
 * @brief Computes the signed determinant.
 * @param[in] A Matrix in row order.
 * @return The determinant, including zero for an exactly singular result.
 */
double determinant(const mat3& A);

/**
 * @brief Inverts a matrix subject to the inertia-tensor determinant guard.
 * @param[in] A Matrix to invert. Collider supplies inertia tensors [g cm²].
 * @return The inverse in the same row order, with reciprocal units.
 * @pre @f$\det A > 10^{-100}@f$ in the supplied units.
 * @warning A determinant at or below the threshold terminates execution, even for an invertible matrix with negative determinant.
 * @see determinant()
 */
mat3 inverse(const mat3& A);

/**
 * @brief Multiplies a matrix by a column vector.
 * @param[in] A Matrix whose rows define the output components.
 * @param[in] v Input column vector.
 * @return The product @f$A\mathbf{v}@f$ in the input coordinate frame.
 */
vec3 multiply(const mat3& A, const vec3& v);

} // namespace matrix3
