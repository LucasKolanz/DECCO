/**
 * @file wada_tangential.hpp
 * @brief Wada sliding, rolling and twisting mechanics for an active contact.
 * @ingroup decco_interactions
 */
#pragma once
#include "interaction_parameters.hpp"
#include "interaction_state.hpp"
#include "../../utilities/math_constants.hpp"
#include "../../utilities/MPI_utilities.hpp"
#include "../../utilities/formatting.hpp"
#include <cmath>
#include <iostream>
#include <limits>

/// @brief Evolve sliding and rolling history and compute incremental twist.
/// @ingroup decco_interactions
/// @see @ref decco_math_wada
namespace interactions::tangential {

/// One mutable history slot and the two orientations that define its local frames.
struct Directions {
    WadaState& state;
    int A, B, e;

    bool active() const
    {
        return !std::isnan(state.n_hats[2*e][0]) && !std::isnan(state.n_hats[2*e+1][0]);
    }

    void clear() const
    {
        constexpr double nan = std::numeric_limits<double>::quiet_NaN();
        state.n_hats[2*e] = state.n_hats[2*e+1] = vec3{nan, nan, nan};
    }

    void store(const vec3& a, const vec3& b) const
    {
        state.n_hats[2*e] = state.q[A].worldToLocal(a);
        state.n_hats[2*e+1] = state.q[B].worldToLocal(b);
    }
};

/// Project excess sliding or rolling displacement back to the critical value.
/// Update both local directions before evaluating the next degree of freedom.
inline void limit(const Directions& pair, vec3& a, vec3& b, double ra, double rb,
                  vec3& displacement, double critical, double length)
{
    const vec3 excess = displacement * (1.0 - critical / length);
    const vec3 direction = excess.normalized();
    const double thetaA = std::acos(a.dot(direction));
    const double thetaB = std::acos(b.dot(direction));
    const double factorA = 1.0 + 1.0 / std::pow(std::tan(thetaA), 2);
    const double factorB = 1.0 + 1.0 / std::pow(std::tan(thetaB), 2);
    a = (a - 0.5 * excess * factorA / ra).normalized();
    b = (b - 0.5 * excess * factorB / rb).normalized();
    pair.store(a, b);
    displacement = critical * displacement / length;
}

struct Contribution {
    vec3 force_a, force_b, torque_a, torque_b;
};

/// The normal points from B to A. Energy is accumulated term by term only
/// on recorded steps. Initialization resets the directions and omits twist.
template<bool Initial>
inline Contribution evaluate(const Directions& pair, const vec3& normal, const vec3& ab,
                             double inverse_distance, double ra, double rb,
                             const vec3& spin_a, const vec3& spin_b, double dt,
                             int step, bool record, double& energy)
{
    const auto& state = pair.state;
    const int e = pair.e;
    if (Initial || (std::isnan(state.n_hats[2*e][0]) && std::isnan(state.n_hats[2*e+1][0])))
        pair.store(-normal, normal);
    vec3 a = state.q[pair.A].localToWorld(state.n_hats[2*e]);
    vec3 b = state.q[pair.B].localToWorld(state.n_hats[2*e+1]);

    const vec3 offset = ra * a - rb * b + (ra + rb) * normal;
    vec3 slide = offset - offset.dot(normal) * normal;
    if constexpr (!Initial) {
        const double critical = state.reducedG[e] * state.a0[e] / (16.0 * pi * state.reducedGstar[e]);
        const double length = slide.norm();
        if (critical < length) {
            std::cout << "CRITICAL SLIDING DISPLACEMENT REACHED AT STEP " << step << std::endl;
            limit(pair, a, b, ra, rb, slide, critical, length);
        }
    }
    const double ks = 8.0 * state.a0[e] * state.reducedGstar[e];
    const vec3 forceA = -ks * slide * (ra + rb - offset.dot(normal)) * inverse_distance;
    const vec3 forceB = -1.0 * forceA;
    const vec3 slideA = -ra * ks * a.cross(slide);
    const vec3 slideB = rb * ks * b.cross(slide);
    const vec3 internalA = -forceA.cross(-ab / 2.0);
    const vec3 internalB = -forceB.cross(ab / 2.0);
    if ((slideA + slideB + internalA + internalB).norm() > 1e-10) {
        MPIsafe_print(std::cerr, "ERROR: sliding degrees of freedom not conserved.\n");
        if constexpr (!Initial) MPIsafe_print(std::cerr, "Step: " + std::to_string(step) + "\n");
        MPIsafe_print(std::cerr, "slidingTorqueA = " + formatting::scientific(slideA) + "\n");
        MPIsafe_print(std::cerr, "slidingTorqueB = " + formatting::scientific(slideB) + "\n");
        MPIsafe_print(std::cerr, "internalTorqueA = " + formatting::scientific(internalA) + "\n");
        MPIsafe_print(std::cerr, "internalTorqueB = " + formatting::scientific(internalB) + "\n");
        MPIsafe_exit(-1);
    }

    // Keep the original integration order for the effective radius.
    const double effective = Initial ? state.reducedR[e] : ra * rb / (ra + rb);
    vec3 roll = effective * (a + b);
    constexpr double threshold = WadaParameters::critical_rolling_displacement;
    const double length = roll.norm();
    if (threshold < length) {
        if constexpr (Initial) {
            std::cerr << "ROLLING DISP GREATER THAN CRIT DISP in init_conditions_JKR\n"
                      << "crit disp: " << threshold << "\nyour disp: " << roll << std::endl;
            MPIsafe_exit(-1);
        } else {
            std::cout << "CRITICAL rolling DISPLACEMENT REACHED AT STEP " << step << std::endl;
            limit(pair, a, b, ra, rb, roll, threshold, length);
        }
    }
    const double kr = 12.0 * pi * state.reducedGamma[e];
    const vec3 rollA = -state.reducedR[e] * kr * a.cross(roll);
    const vec3 rollB = -state.reducedR[e] * kr * b.cross(roll);
    if ((rollA + rollB).norm() > 1e-10) {
        MPIsafe_print(std::cerr, "ERROR: Rolling forces and torques are not conserved.\n");
        if constexpr (!Initial) MPIsafe_print(std::cerr, "Step: " + std::to_string(step) + "\n");
        MPIsafe_print(std::cerr, "rollingTorqueA = " + formatting::scientific(rollA) + "\n");
        MPIsafe_print(std::cerr, "rollingTorqueB = " + formatting::scientific(rollB) + "\n");
        MPIsafe_exit(-1);
    }
    Contribution result{forceA, forceB, slideA + rollA, slideB + rollB};
    if (record) {
        energy += 0.5 * ks * slide.dot(slide);
        energy += 0.5 * kr * roll.dot(roll);
    }
    if constexpr (!Initial) {
        // Twist is the increment for this timestep, with no persistent twist array.
        vec3 twist = (spin_a - spin_b).dot(normal) * dt * normal;
        const double a0 = state.a0[e];
        const double kt = (16.0/3.0) * state.reducedG[e] * a0 * a0 * a0;
        constexpr double critical = 1.0 / (16.0 * pi);
        const double angle = twist.norm();
        if (critical < angle) {
            std::cout << "CRITICAL twisting DISPLACEMENT REACHED AT STEP " << step << std::endl;
            twist = critical * twist / angle;
        }
        const vec3 torque = -kt * twist;
        result.torque_a += torque;
        result.torque_b += -torque;
        if (record) energy += 0.5 * kt * twist.dot(twist);
    }
    return result;
}

} // namespace interactions::tangential
