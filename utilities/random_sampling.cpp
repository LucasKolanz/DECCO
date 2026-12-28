/**
 * @file random_sampling.cpp
 * @brief Preserves the draw order and proposal bounds of seeded simulations.
 * @details The density helpers evaluate trial points without consuming random numbers. The
 * samplers choose proposals and acceptance thresholds. Moving a draw across a rejection test
 * changes the sequence used for subsequent particles.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#include "random_sampling.hpp"
#include "random_engine.hpp"
#include <cmath>

namespace random_sampling {
namespace {
/**
 * @brief Evaluates the Maxwell density used in the speed acceptance test.
 * @param[in] a Positive thermal speed scale [cm/s].
 * @param[in] speed Trial speed [cm/s].
 * @return Probability density [s/cm], also evaluated at the mode to bound proposals.
 */
double maxwell_density(double a, double speed)
{
    return std::sqrt(2 / M_PI) * (std::pow(speed, 2) / std::pow(a, 3))
        * std::exp(-std::pow(speed, 2) / (2 * std::pow(a, 2)));
}

/**
 * @brief Evaluates the lognormal density used in the rejection test.
 * @param[in] value Positive trial value on the same scale as the mode.
 * @param[in] sigma Positive standard deviation of the natural logarithm [dimensionless].
 * @param[in] mode Positive location of the density maximum.
 * @return Density in reciprocal units of the sampled quantity.
 */
double lognormal_density(double value, double sigma, double mode)
{
    return M_2_SQRTPI / (value * sigma * 2 * M_SQRT2)
        * std::exp(-std::pow(std::log(value / mode) - std::pow(sigma, 2), 2)
                   / (2 * std::pow(sigma, 2)));
}
} // namespace

vec3 rand_unit_vec3()
{
    // Separate statements keep the component draw order independent of argument evaluation.
    const double x = random_engine::random_gaussian();
    const double y = random_engine::random_gaussian();
    const double z = random_engine::random_gaussian();
    return vec3(x, y, z).normalized();
}

vec3 rand_vec3(double outer_radius, double inner_radius)
{
    const double r3 = outer_radius * outer_radius * outer_radius;
    const double radius = std::cbrt(random_engine::rand_between(inner_radius, r3));
    return rand_unit_vec3() * radius;
}

// Retain the proposal bounds and arithmetic order for seeded simulations.
double max_bolt_dist(double a)
{
    const double sigma = a * std::sqrt((3 * M_PI - 8) / M_PI);
    const double peak = maxwell_density(a, a * M_SQRT2);
    double speed, test;
    do {
        const double proposal = random_engine::rand_between(0, 20 * M_SQRT2 * a * sigma);
        speed = proposal / (a * M_SQRT2);
        test = random_engine::rand_between(0, peak);
    } while (test > maxwell_density(a, speed));
    return speed;
}

double lognorm_dist(double mode, double sigma)
{
    const double peak = lognormal_density(mode, sigma, mode);
    double value, test;
    do {
        const double proposal = random_engine::rand_between(0, 20 * mode * sigma);
        // Retain this scale factor for seeded replay. It also fixes the upper bound at 20 * sigma.
        value = proposal / mode;
        test = random_engine::rand_between(0, peak);
    } while (test > lognormal_density(value, sigma, mode));
    return value;
}

} // namespace random_sampling
