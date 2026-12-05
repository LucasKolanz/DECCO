#pragma once
#include "../utilities/vec3.hpp"
#include <string>
class Ball_group;

/// Aggregate and group measurements. Owns no storage; requires initialized arrays.
/// getMass/getRmin/getRmax refresh their existing attribute caches.
/// COM/VCOM require a positive, current attrs.m_total. Group COM requires a nonempty group.
/// Extrema and radius require at least one particle. Local inertia requires body offsets.
namespace aggregate_properties {
vec3 calc_group_com(const Ball_group& state, const int group_num);
double calc_group_mass(const Ball_group& state, const int group_num);
vec3 calc_momentum(const Ball_group& state, const std::string& of);
double getRadius(const Ball_group& state, const vec3& center);
vec3 getCOM(const Ball_group& state);
vec3 getVCOM(const Ball_group& state);
mat3 calc_group_moi_world(const Ball_group& state, const int& group_num, const vec3& group_com);
mat3 calc_group_moi_local(const Ball_group& state, const int& group_num);
double getMass(Ball_group& state);
double getRmin(Ball_group& state);
double getRmax(Ball_group& state);
double getMmin(const Ball_group& state);
double getMmax(const Ball_group& state);
}
