#pragma once

class vec3;

namespace connectivity {

// All particles must be reachable through contacts. A contact requires
// distance < 1.01 * (radius_i + radius_j). Empty groups are invalid.
bool is_connected(const vec3* positions, const double* radii, int count);

} // namespace connectivity
