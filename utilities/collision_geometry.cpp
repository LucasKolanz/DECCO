/**
 * @file collision_geometry.cpp
 * @brief Constructs the impact plane and tests particle trajectories against spheres.
 * @details The basis stores axes as columns. The order of the cross products fixes how signed
 * offsets map to world space. The intersection test uses the entire line, so callers that require
 * a future hit must also check direction.
 * @par Candidate offset search in Collider
 * @dot
 * digraph placement {
 *   bgcolor="transparent"; ranksep=0.28;
 *   node [shape=box, style="rounded,filled", fillcolor="#edf5fb", color="#416786", fontname="Helvetica", fontsize=11];
 *   edge [color="#425b73", arrowsize=0.65, fontname="Helvetica", fontsize=10];
 *   start [label="Place a projectile for a collision"];
 *   basis [label="Build the local basis"]; draw [label="Draw offsets in two axes perpendicular to direction of velocity."];
 *   shift [label="Resolve the world displacement"]; hit [shape=diamond,label="Any pair intersects?",fillcolor="#fff1ce"];
 *   move [label="Apply the translation in Collider"];
 *   start -> basis -> draw -> shift -> hit;
 *   hit -> draw [label=" no"]; hit -> move [label=" yes"];
 * }
 * @enddot
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#include "collision_geometry.hpp"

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
