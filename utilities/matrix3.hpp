#pragma once

#include "vec3.hpp"
#include <array>

// Rows are stored in order, including in restart files. Index as A[row][column].
using mat3 = std::array<vec3, 3>;

namespace matrix3 {

double determinant(const mat3& A);

// Preserve Collider's inertia-tensor guard. A determinant <= 1e-100
// terminates the simulation through MPIsafe_exit.
mat3 inverse(const mat3& A);

// Multiply a matrix by a column vector.
vec3 multiply(const mat3& A, const vec3& v);

} // namespace matrix3
