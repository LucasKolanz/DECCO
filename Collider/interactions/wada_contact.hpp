/**
 * @file wada_contact.hpp
 * @brief Combine JKR normal and Wada tangential mechanics for one CPU pair.
 * @ingroup decco_interactions
 */
#pragma once
#include "jkr_normal.hpp"
#include "wada_tangential.hpp"

namespace interactions::wada_contact {

/// Fresh contacts require positive overlap. Preserve the strict inequalities
/// at zero and at pull-off, including the history at exact equality.
template<bool Initial>
inline bool engaged(const tangential::Directions& pair, double overlap,
                    double alpha, double reduced_radius)
{
    if (overlap > 0) return true;
    if constexpr (Initial) {
        pair.clear();
    } else if (overlap < 0 && pair.active()) {
        const double limit = jkr::break_overlap(alpha, reduced_radius);
        if (overlap < limit) pair.clear();
        return overlap > limit;
    }
    return false;
}

struct Contact {
    vec3 force_a, force_b, torque_a, torque_b;
    bool active;
};

/// ab points from A to B. The caller owns traversal and applies forces and
/// torques to the particles. Only this pair's directions and recorded PE change.
template<bool Initial>
inline Contact evaluate(WadaState& state, int A, int B, int e, const vec3& ab,
                        double distance, double overlap, const double* radii,
                        const double* masses, const vec3* velocities, const vec3* spins,
                        double dt, int step, bool record, double& energy)
{
    const tangential::Directions pair{state, A, B, e};
    const jkr::Pair p{state.reducedR[e], state.reducedE[e], state.reducedGamma[e]};
    const double alpha = jkr::coefficient<Initial>(p);
    if (!engaged<Initial>(pair, overlap, alpha, p.radius))
        return {{0,0,0}, {0,0,0}, {0,0,0}, {0,0,0}, false};

    const double inverse = 1.0 / distance;
    const vec3 normal = -ab * inverse;
    const double radius = jkr::contact_radius<Initial>(p.radius, alpha, overlap);
    const double mass = (masses[A] * masses[B]) / (masses[A] + masses[B]);
    const double speed = (velocities[B] - velocities[A]).dot(Initial ? ab / distance : ab * inverse);
    const vec3 force = jkr::force<Initial>(p, radius, mass, speed) * normal;
    const auto t = tangential::evaluate<Initial>(pair, normal, ab, inverse, radii[A], radii[B],
                                                 spins[A], spins[B], dt, step, record, energy);
    if (record) energy += jkr::potential<Initial>(p, radius);
    return {force + t.force_a, -force + t.force_b, t.torque_a, t.torque_b, true};
}

} // namespace interactions::wada_contact
