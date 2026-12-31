/**
 * @file collision_setup.hpp
 * @brief Resolve the relative speed and prepare two aggregates for impact.
 * @ingroup decco_collision_setup
 */
#pragma once
#include "../utilities/vec3.hpp"

class Ball_group;
struct Ball_group_attributes;

/// @brief Resolve the relative speed and prepare two aggregates for impact.
/// @ingroup decco_collision_setup
namespace collision_setup {

/**
 * @brief Translate the projectile transversely until a projected pair intersects.
 * @param[in,out] projectile Projectile with nonzero center-of-mass velocity.
 * @param[in] target Target with initialized particle data.
 * @return Sampled shift in cm. Its negative has already been applied.
 * @pre The velocity must define a transverse basis and both groups must be nonempty.
 * @warning The search tests infinite lines and has no attempt limit.
 */
vec3 random_offset(Ball_group& projectile, Ball_group& target);

/**
 * @brief Estimate the interaction energy between two effective spheres.
 * @param[in] attrs Job attraction parameters.
 * @param[in] projectile Projectile with initialized particle data.
 * @param[in] target Target with initialized particle data.
 * @return Setup potential in erg. Dry linear contact returns zero.
 */
double calc_group_noncontact_PE(const Ball_group_attributes& attrs, Ball_group& projectile, Ball_group& target);

/**
 * @brief Set the relative speed from the noncontact energy estimate.
 * @param[in,out] attrs Job settings receiving v_custom.
 * @param[in] eta Positive dimensionless energy ratio.
 * @param[in] projectile Projectile with initialized particle data.
 * @param[in] target Target with initialized particle data.
 * @return Computed speed in cm/s.
 * @throws std::invalid_argument For positive eta with no additional attraction.
 */
double calc_eta_velocity(Ball_group_attributes& attrs, double eta, Ball_group& projectile, Ball_group& target);

/**
 * @brief Sample a thermal speed by rejection.
 * @param[in] temp Positive temperature in K.
 * @param[in] mass Positive projectile mass in g.
 * @return Speed in cm/s before assigning direction.
 * @see random_sampling::max_bolt_dist
 */
double calc_max_bolt_velocity(double temp, double mass);

/**
 * @brief Add opposing velocity increments, offset the projectile and remove overlaps.
 * @param[in] attrs Mode, positive relative speed in cm/s and dimensionless impact parameter.
 * @param[in,out] projectile Projectile with cached radius, mass and minimum monomer radius.
 * @param[in,out] target Target receiving a velocity increment and refreshed initial radius.
 * @details Existing velocities are retained. The offset uses the projectile velocity after the kick.
 * @see @ref decco_collision_guide
 */
void pos_and_vel_for_collision(const Ball_group_attributes& attrs, Ball_group& projectile, Ball_group& target);

/**
 * @brief Resolve eta, then temperature, then an explicit speed in order of priority.
 * @param[in,out] attrs Job settings receiving the chosen speed in cm/s.
 * @param[in] projectile Projectile with initialized particle data.
 * @param[in] target Target with initialized particle data.
 * @warning With both selectors disabled, a negative speed logs an error and remains negative.
 */
void overwrite_v_custom(Ball_group_attributes& attrs, Ball_group& projectile, Ball_group& target);

/**
 * @brief Test for strict monomer overlap between the two groups.
 * @param[in] projectile Projectile with initialized particle data.
 * @param[in] target Target with initialized particle data.
 * @return False for exact tangency or an empty group. Displacements are nonperiodic.
 */
bool is_touching(Ball_group& projectile, Ball_group& target);

/**
 * @brief Retract the projectile along the negative approach direction.
 * @param[in] projectile_direction Finite nonzero vector used without normalization.
 * @param[in,out] projectile Projectile translated in steps scaled by the smaller cached minimum radius.
 * @param[in] target Target with initialized particle data.
 * @pre Both cached minimum radii are positive for an overlapping pair.
 * @warning The loop has no iteration cap. Position changes do not refresh rigid or property caches.
 */
void moveApart(const vec3& projectile_direction, Ball_group& projectile, Ball_group& target);
}
