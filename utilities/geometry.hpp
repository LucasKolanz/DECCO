#pragma once

#include "vec3.hpp"
#include "linalg.hpp"

namespace geometry {

linalg::aliases::double3 to_double3(const vec3& v);
vec3 to_vec3(const linalg::aliases::double3& v);

// Test the infinite line through position in either direction. Tangency counts.
// The velocity must be nonzero.
bool line_sphere_intersect(const vec3& position, const vec3& velocity,
                           const vec3& center, double radius);

// The first axis follows the input. The second points along x cross global Z,
// and the third along y cross x. Requires a nonzero direction off the Z axis.
linalg::aliases::double3x3 local_coordinates(const linalg::aliases::double3& x);

// Resolve the two transverse components into a world-space displacement.
vec3 perpendicular_shift(const linalg::aliases::double3x3& basis, double y, double z);

} // namespace geometry
