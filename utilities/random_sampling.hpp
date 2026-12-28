/**
 * @file random_sampling.hpp
 * @brief Sampling particle locations, sizes and collision speeds.
 * @details Use these routines when a physical quantity requires multiple primitive draws. Callers
 * choose the spatial or thermal scale. The engine owns the sequence, so each rejected proposal
 * affects the draws available to later operations.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#pragma once

#include "vec3.hpp"

/**
 * @brief Sampling particle locations, sizes and collision speeds.
 * @details These routines advance random_engine. Use the same call order and parameters on each MPI rank.
 * Rejection sampling consumes a variable number of draws.
 * @ingroup decco_utilities
 */
namespace random_sampling {

/**
 * @brief Draws an isotropic direction from three independent standard normal components.
 * @return A dimensionless unit vector.
 * @see random_engine::random_gaussian()
 */
vec3 rand_unit_vec3();

/**
 * @brief Samples a position uniformly by volume about the origin.
 * @details The radius is @f$r=\sqrt[3]{b+u(R^3-b)}@f$ for unit uniform draw @f$u@f$.
 * @param[in] outer_radius Outer radius @f$R@f$ [cm].
 * @param[in] inner_radius Lower bound @f$b@f$ on cubed radius [cm³]. Defaults to zero.
 * @pre @f$0\le b\le R^3@f$.
 * @return Position relative to the origin [cm].
 * @warning To exclude an inner sphere of radius @f$r_0@f$, pass @f$r_0^3@f$ as the second argument.
 * @see rand_unit_vec3()
 */
vec3 rand_vec3(double outer_radius, double inner_radius = 0);

/**
 * @brief Samples a Maxwell–Boltzmann speed by rejection.
 * @param[in] a Positive thermal speed scale @f$\sqrt{k_B T/m}@f$ [cm/s].
 * @return A speed [cm/s], with no direction attached.
 * @note The proposal is bounded above by @f$20a\sqrt{(3\pi-8)/\pi}@f$.
 */
double max_bolt_dist(double a);

/**
 * @brief Samples a lognormal variate by rejection.
 * @param[in] mode Positive density peak, e.g. a monomer radius [cm] or a particle count [dimensionless].
 * @param[in] sigma Positive standard deviation of the natural logarithm [dimensionless].
 * @return A sample on the numerical scale of @p mode.
 * @warning The implementation divides its proposal by @p mode before testing it.
 * The resulting upper bound is @f$20\sigma@f$, independent of the supplied mode.
 */
double lognorm_dist(double mode, double sigma);

} // namespace random_sampling
