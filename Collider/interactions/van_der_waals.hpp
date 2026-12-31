/**
 * @file van_der_waals.hpp
 * @brief CPU attraction between two spheres with radii and surface gap in cm.
 * @details Callers supply the effective gap h. Force evaluation uses a positive
 * minimum gap. Legacy energy estimates have their own separation conventions.
 * @ingroup decco_interactions
 */
#pragma once

#include "interaction_parameters.hpp"
#include <cmath>

/// @brief Surface attraction evaluated at a caller-supplied gap.
/// @ingroup decco_interactions
/// @see @ref decco_math_vdw
namespace interactions::vdw {

/// Force magnitude [dyn] at initialization and during timestep calibration.
inline double initial_force(const VanDerWaalsParameters& p, double Ra, double Rb, double h)
{
    const double d1 = h * h + 2 * Ra * h + 2 * Rb * h;
    const double d2 = d1 + 4 * Ra * Rb;
    return p.hamaker_constant / 6 * 64 * Ra * Ra * Ra * Rb * Rb * Rb *
           ((h + Ra + Rb) / (d1 * d1 * d2 * d2));
}

/// Force magnitude [dyn] during integration. Keep the reciprocal and product
/// ordering separate from initial_force to preserve floating-point trajectories.
inline double step_force(const VanDerWaalsParameters& p, double Ra, double Rb, double h)
{
    const double d1 = h * h + 2 * Ra * h + 2 * Rb * h;
    const double d2 = d1 + 4 * Ra * Rb;
    const double numerator = 64 * p.hamaker_constant * Ra * Ra * Ra * Rb * Rb * Rb * (h + Ra + Rb);
    return numerator * (1 / (6 * d1 * d1 * d2 * d2));
}

/// Pair potential [erg] at the supplied gap, excluding elastic energy.
inline double potential(const VanDerWaalsParameters& p, double Ra, double Rb, double h)
{
    const double sum = Ra + Rb;
    const double diff = Ra - Rb;
    const double z = sum + h;
    const double twice_product = 2 * Ra * Rb;
    const double denom_sum = z * z - sum * sum;
    const double denom_diff = z * z - diff * diff;
    return -p.hamaker_constant / 6 *
           (twice_product / denom_sum + twice_product / denom_diff + std::log(denom_sum / denom_diff));
}

} // namespace interactions::vdw
