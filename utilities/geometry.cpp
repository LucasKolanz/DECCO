/**
 * @file geometry.cpp
 * @brief Constructs the impact plane and tests particle trajectories against spheres.
 * @ingroup decco_utilities
 */

#include "geometry.hpp"

namespace geometry {
using linalg::aliases::double3;
using linalg::aliases::double3x3;

double3 to_double3(const vec3& v)
{
    return {v.x, v.y, v.z};
}


vec3 to_vec3(const linalg::aliases::double3& v)
{
    return {v.x, v.y, v.z};
}


bool line_sphere_intersect(const vec3& position, const vec3& velocity,
                           const vec3& center, double radius)
{
    const vec3 direction = velocity.normalized();
    const vec3 offset = position - center;
    const double projection = direction.dot(offset);
    const double discriminant = projection * projection - (offset.normsquared() - radius * radius);
    return !(discriminant < 0);
}


double3x3 local_coordinates(const linalg::aliases::double3& x)
{
    const auto x_hat = linalg::normalize(x);
    const auto y = linalg::cross(x_hat, double3(0, 0, 1));
    // Reversing these operands would reflect the second transverse coordinate.
    const auto z = linalg::cross(y, x_hat);
    return double3x3(x_hat, linalg::normalize(y), linalg::normalize(z));
}

vec3 perpendicular_shift(const linalg::aliases::double3x3& basis, double y, double z)
{
    return to_vec3(basis.y * y + basis.z * z);
}

} // namespace geometry
