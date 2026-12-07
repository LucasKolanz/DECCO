#pragma once
#include "../utilities/vec3.hpp"
class Ball_group;

/// Setup transformations of particle positions, velocities, and spins.
/// Like the existing const Ball_group methods, these mutate pointer-owned arrays.
/// Half-step values, accelerations, diagnostics, and rigid state are not updated.
namespace aggregate_transformations {
/// Spin selected particles about the entire aggregate COM, as in the legacy API.
void wspin(const Ball_group& state, const int g, const vec3& angvel);
/// Add orbital velocity and intrinsic spin about the aggregate COM.
void spin(const Ball_group& state, const vec3& angvel);
void kick(const Ball_group& state, const vec3& vec);
void move(const Ball_group& state, const vec3& vec);
void zeroVel(const Ball_group& state);
void zeroAngVel(const Ball_group& state);
/// Center positions using the existing cached total mass; it must be current.
void to_origin(const Ball_group& state);
/// Rotate positions, velocities, and spins about the origin; angle in radians.
void rotAll(const Ball_group& state, const char axis, const double angle);
}
