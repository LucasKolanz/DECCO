/**
 * @file random_engine.hpp
 * @brief Process-local random engine and restart state.
 * @details Use this interface for primitive draws and to capture the sequence at a restart
 * boundary. Each rank owns its engine and participates in broadcasts. Call from one thread per
 * process, in matching order across ranks.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#pragma once

#include <cstddef>
#include <string>

/**
 * @brief Process-local random engine and restart state.
 * @details Each rank advances one shared std::mt19937_64 engine. Draw calls broadcast the result from rank zero.
 * @pre Use one calling thread per process. Seed each rank identically and make the same draws in the same order.
 * @note Distribution implementations can differ between standard libraries. Use the same toolchain for exact replay.
 * @ingroup decco_utilities
 */
namespace random_engine {

/**
 * @brief Resets this process to the beginning of a random sequence.
 * @param[in] seed Initial engine seed. The caller coordinates seeds across ranks.
 * @note To resume partway through a sequence, use restore_rng_state().
 */
void seed_generators(std::size_t seed);

/**
 * @brief Captures the local random engine without advancing it.
 * @return Version identifier, decimal checksum and engine payload separated by spaces.
 * @throws std::runtime_error The engine cannot be serialized.
 * @see shared_rng_state()
 */
std::string serialize_rng_state();
/**
 * @brief Restores a previously saved engine on the calling rank.
 * @param[in] state Complete record produced by serialize_rng_state().
 * @post The next draw continues the saved sequence. Validation failure leaves the previous engine intact.
 * @throws std::invalid_argument The version, checksum or engine payload is invalid.
 */
void restore_rng_state(const std::string& state);
/**
 * @brief Checks that a single checkpoint represents every rank.
 * @pre All ranks enter the collective at the same save boundary.
 * @return The common serialized state without consuming a draw.
 * @throws std::runtime_error Serialization fails or rank states differ.
 * @see serialize_rng_state()
 */
std::string shared_rng_state();

/**
 * @brief Draws one normal variate.
 * @param[in] mean Center of the distribution.
 * @param[in] standard_deviation Positive width in the same units as the mean.
 * @return A Gaussian sample. The default distribution has zero mean and unit variance.
 */
double random_gaussian(double mean = 0, double standard_deviation = 1);
/**
 * @brief Scales a uniform real draw to the requested interval.
 * @param[in] min Lower endpoint.
 * @param[in] max Upper endpoint, at least @p min.
 * @return @f$a+u(b-a)@f$ for endpoints @f$a,b@f$ and a unit draw @f$0\le u<1@f$.
 */
double rand_between(double min, double max);
/**
 * @brief Draws a uniform integer with both endpoints included.
 * @param[in] min Smallest permissible result.
 * @param[in] max Largest permissible result, at least @p min.
 * @return A sampled integer in the closed interval.
 */
int rand_int_between(int min, int max);

} // namespace random_engine
