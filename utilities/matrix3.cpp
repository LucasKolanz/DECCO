/**
 * @file matrix3.cpp
 * @brief Evaluates determinants and the cofactor inverse used for inertia tensors.
 * @details The cofactor inverse assumes a positive determinant above the inertia cutoff. A
 * negative determinant also triggers the fatal diagnostic. Review this restriction before
 * applying the inverse to other matrices.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#include "matrix3.hpp"
#include "MPI_utilities.hpp"
#include "formatting.hpp"
#include <iostream>

namespace matrix3 {

double determinant(const mat3& A)
{
    return A[0][0] * (A[1][1]*A[2][2] - A[1][2]*A[2][1])
         - A[0][1] * (A[1][0]*A[2][2] - A[1][2]*A[2][0])
         + A[0][2] * (A[1][0]*A[2][1] - A[1][1]*A[2][0]);
}

mat3 inverse(const mat3& A)
{
    const double det = determinant(A);
    if (det <= 1e-100) {
        MPIsafe_print(std::cerr, "ERROR: matrix determinant is " + formatting::scientific(det, 6)
                      + ". Expected a value greater than 1e-100.\n");
        MPIsafe_exit(-1);
    }

    // Compute the reciprocal once and preserve the product order of the inertia calculation.
    const double scale = 1.0 / det;
    return {{
        vec3{(A[1][1]*A[2][2] - A[1][2]*A[2][1]) * scale,
             (A[0][2]*A[2][1] - A[0][1]*A[2][2]) * scale,
             (A[0][1]*A[1][2] - A[0][2]*A[1][1]) * scale},
        vec3{(A[1][2]*A[2][0] - A[1][0]*A[2][2]) * scale,
             (A[0][0]*A[2][2] - A[0][2]*A[2][0]) * scale,
             (A[0][2]*A[1][0] - A[0][0]*A[1][2]) * scale},
        vec3{(A[1][0]*A[2][1] - A[1][1]*A[2][0]) * scale,
             (A[0][1]*A[2][0] - A[0][0]*A[2][1]) * scale,
             (A[0][0]*A[1][1] - A[0][1]*A[1][0]) * scale}
    }};
}

vec3 multiply(const mat3& A, const vec3& v)
{
    return {
        A[0][0]*v[0] + A[0][1]*v[1] + A[0][2]*v[2],
        A[1][0]*v[0] + A[1][1]*v[1] + A[1][2]*v[2],
        A[2][0]*v[0] + A[2][1]*v[1] + A[2][2]*v[2]
    };
}

} // namespace matrix3
