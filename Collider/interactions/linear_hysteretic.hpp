/**
 * @file linear_hysteretic.hpp
 * @brief CPU linear spring, kinetic sliding and rolling resistance for one contact.
 * @details Pair traversal, distance history and attraction belong to the caller.
 * @ingroup decco_interactions
 */
#pragma once

#include "interaction_parameters.hpp"
#include "../../utilities/vec3.hpp"

/// @brief Linear contact with kinetic sliding and rolling resistance.
/// @ingroup decco_interactions
/// @see @ref decco_math_linear
namespace interactions::linear_hysteretic {

/// Contact contribution only. Particle B receives the opposite force.
struct Contact {
    vec3 force_a;  ///< Force on A [dyn].
    vec3 torque_a; ///< Torque about A's center [erg].
    vec3 torque_b; ///< Torque about B's center [erg].
};

/// Initialization uses loading_stiffness directly. During integration an
/// unchanged separation counts as unloading, as in the original CPU loop.
inline double step_stiffness(const LinearHystereticParameters& p, double distance, double previous)
{
    return distance >= previous ? p.unloading_stiffness : p.loading_stiffness;
}

/// Preserve DECCO's recorded elastic energy for the pair [erg].
inline double potential(double k, double overlap)
{
    return 0.5 * k * overlap * overlap;
}

/// Evaluate an overlapping pair with distinct centers. ab points from A to B
/// in cm. Velocities are full-step values in cm/s and spins are in rad/s.
inline Contact evaluate(const LinearHystereticParameters& p, double k,
                        const vec3& ab, double distance, double overlap,
                        double radius_a, double radius_b,
                        const vec3& velocity_a, const vec3& velocity_b,
                        const vec3& spin_a, const vec3& spin_b)
{
    const vec3 elastic = -k * overlap * 0.5 * (ab / distance);
    const double normal_load = elastic.norm();
    const double sum = radius_a + radius_b;
    const vec3 arm_a = ab * radius_a / sum;
    const vec3 arm_b = -ab * radius_b / sum;

    // Preserve the original slip convention, including arm_a for both spins.
    const vec3 dv = velocity_b - velocity_a;
    const vec3 slip = dv - dv.dot(ab) * (ab / (distance * distance))
                      - spin_a.cross(arm_a) - spin_b.cross(arm_a);
    const double speed = slip.norm();
    vec3 sliding{0, 0, 0};
    if (speed > 1e-13)
        sliding = p.sliding_friction * normal_load * (slip / speed);

    vec3 rolling{0, 0, 0};
    const vec3 spin = spin_a - spin_b;
    if (spin.norm() > 1e-13) {
        const vec3 direction = spin.cross(arm_a);
        const double length = direction.norm();
        // Pure axial spin produces no rolling resistance.
        if (length > 0)
            rolling = -p.rolling_friction * normal_load * direction / length;
    }
    const vec3 couple = (0.5 * (arm_a - arm_b)).cross(rolling);
    return {elastic + sliding, arm_a.cross(sliding) + couple, arm_b.cross(-sliding) - couple};
}

} // namespace interactions::linear_hysteretic
