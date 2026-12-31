/**
 * @file jkr_normal.hpp
 * @brief JKR normal contact mechanics in CGS units.
 * @details The initialization and integration paths retain their respective
 * floating-point evaluation orders and damping coefficients.
 * @ingroup decco_interactions
 */
#pragma once
#include "interaction_parameters.hpp"
#include "../../utilities/math_constants.hpp"
#include <cmath>

/// @brief Normal force and recorded energy of an engaged adhesive pair.
/// @ingroup decco_interactions
/// @see @ref decco_math_jkr
namespace interactions::jkr {

/// Reduced radius [cm], Young's modulus [dyn/cm²] and combined surface energy [erg/cm²].
struct Pair {
    double radius, young, gamma;
};

/// Return the JKR coefficient alpha [cm³] from reduced properties.
/// The two phases retain their original division and reciprocal orders.
template<bool Initial>
inline double coefficient(const Pair& p)
{
    const double numerator = 2.0 * pi * p.gamma * p.radius * p.radius;
    if constexpr (Initial) return numerator * (1.0 / p.young);
    return numerator / p.young;
}

/// Signed overlap [cm] at the adhesive separation limit.
inline double break_overlap(double alpha, double radius)
{
    return -0.75 * std::cbrt(0.25) * std::pow(alpha, 2.0/3.0) / radius;
}

/// Return the instantaneous contact radius [cm] on the stable branch.
/// @pre The contact passed the engagement test. Supply reduced radius [cm],
/// alpha [cm³] and signed overlap [cm]. This value varies with separation.
template<bool Initial>
inline double contact_radius(double radius, double alpha, double overlap)
{
    const double base = Initial ? 4 * radius * (1.0/3.0) : 4 * radius / 3.0;
    const double beta = std::pow(base, 3);
    const double term = Initial ? alpha * alpha / 4 : 0.25 * alpha * alpha;
    const double root = std::sqrt(term + beta * overlap * overlap * overlap);
    const double lambda = std::cbrt(0.5 * alpha + root) + std::cbrt(0.5 * alpha - root);
    return 0.5 * std::sqrt(alpha / lambda)
         + 0.5 * std::sqrt(2.0 * std::sqrt(alpha * lambda) - lambda * lambda);
}

/// Signed force [dyn], positive for repulsion. Speed is positive on separation.
template<bool Initial>
inline double force(const Pair& p, double a, double reduced_mass, double speed)
{
    const double numerator = 4.0 * p.young * a * a * a;
    const double elastic = Initial ? numerator * (1.0 / (3.0 * p.radius))
                                   : numerator / (3.0 * p.radius);
    const double surface = Initial ? pi * p.young * p.gamma / 2.0 : 0.5 * pi * p.young * p.gamma;
    const double adhesive = 4.0 * std::sqrt(surface) * std::sqrt(a) * a;
    constexpr double ratio = Initial ? WadaParameters::initial_normal_damping_ratio
                                     : WadaParameters::normal_damping_ratio;
    const double damping = -2.0 * ratio * std::sqrt(reduced_mass * (2 * p.young * a)) * speed;
    return (elastic - adhesive) + damping;
}

/// Normal elastic and surface potential [erg] for contact radius a [cm].
template<bool Initial>
inline double potential(const Pair& p, double a)
{
    const double first = 8.0 * p.young * std::pow(a, 5);
    const double second = 8.0 * std::sqrt(pi * p.gamma * p.young) * std::pow(a, 3.5);
    const double d1 = 15.0 * p.radius * p.radius;
    const double d2 = 3.0 * p.radius;
    if constexpr (Initial)
        return first * (1.0/d1) - second * (1.0/d2) + 2.0 * pi * p.gamma * a * a;
    return first / d1 - second / d2 + 2.0 * pi * p.gamma * a * a;
}

} // namespace interactions::jkr
