/**
 * @file wada_contact.hpp
 * @brief Combine JKR normal and Wada tangential mechanics for one CPU pair.
 * @ingroup decco_interactions
 */
#pragma once
#include "jkr_normal.hpp"
#include "wada_tangential.hpp"

/// @brief Decide whether a bond acts and combine its force contributions.
/// @ingroup decco_interactions
/// @see @ref decco_math_jkr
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

/// Contributions for the current evaluation, independent of the history flag.
struct Contact {
    vec3 force_a, force_b, torque_a, torque_b; ///< World forces [dyn] and center torques [dyn cm].
    bool active; ///< False at exact touch and at the separation limit even if directions persist.
};

/**
 * @brief Evaluate one Wada pair, including contact creation and separation.
 * @tparam Initial Reset directions on fresh initialization and omit damping and twist.
 * @param[in,out] state Allocated Wada state. Only this pair's direction slots can change.
 * @param[in] A Higher particle index.
 * @param[in] B Lower particle index.
 * @param[in] e Packed pair slot for A and B.
 * @param[in] ab Displacement from A to B [cm].
 * @param[in] distance Positive center separation [cm].
 * @param[in] overlap Sum of radii minus distance [cm].
 * @param[in] radii Monomer radii [cm].
 * @param[in] masses Monomer masses [g].
 * @param[in] velocities Full-step velocities [cm/s].
 * @param[in] spins Full-step angular velocities [rad/s].
 * @param[in] dt Integration interval [s], zero for initialization.
 * @param[in] step Step number used in diagnostics.
 * @param[in] record Add potential energy when true. History evolves on either setting.
 * @param[in,out] energy Accumulated potential energy [erg].
 * @return Forces and torques on both particles, zero when the pair is skipped.
 */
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
