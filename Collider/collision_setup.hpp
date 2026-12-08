#pragma once
#include "../utilities/vec3.hpp"

class Ball_group;
struct Ball_group_attributes;

/// Collision speed selection and initial placement of projectile and target.
/// Does not own particles, allocate simulation storage, or integrate motion.
/// Requires initialized masses/radii and appropriate attributes. Speed selection
/// retains the existing eta > temperature > explicit-speed precedence.
namespace collision_setup {
/// Sample an intersecting trajectory offset; move projectile by minus the returned shift.
vec3 random_offset(Ball_group& projectile, Ball_group& target);
/// Existing effective-sphere estimate of inter-group potential energy (erg).
double calc_group_noncontact_PE(const Ball_group_attributes& attrs, Ball_group& projectile, Ball_group& target);
/// Compute the existing eta-based speed and store it in attrs.v_custom (cm/s).
double calc_eta_velocity(Ball_group_attributes& attrs, double eta, Ball_group& projectile, Ball_group& target);
/// Draw a Maxwell-Boltzmann speed using temperature (K) and mass (g).
double calc_max_bolt_velocity(double temp, double mass);
/// Add opposite COM velocity kicks, apply the impact offset, and separate overlaps.
/// Existing particle velocities are retained; this routine adds kicks to them.
void pos_and_vel_for_collision(const Ball_group_attributes& attrs, Ball_group& projectile, Ball_group& target);
/// Update the requested speed from eta or temperature, or retain an explicit value.
void overwrite_v_custom(Ball_group_attributes& attrs, Ball_group& projectile, Ball_group& target);
/// True if any projectile/target monomers strictly overlap; exact touching is
/// false. Uses ordinary displacement (no periodic wrapping); empty input is false.
bool is_touching(Ball_group& projectile, Ball_group& target);
/// Translate the whole projectile by -min(cached r_min)*projectile_direction
/// until no cross-aggregate pair overlaps. Target and non-position state remain
/// unchanged. Direction is not normalized; property/rigid caches are not refreshed.
/// Requires positive cached minima and a finite nonzero direction when overlapping.
/// Retains the legacy loop without an iteration limit.
void moveApart(const vec3& projectile_direction, Ball_group& projectile, Ball_group& target);
}
