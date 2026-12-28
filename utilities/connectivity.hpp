/**
 * @file connectivity.hpp
 * @brief Particle connectivity in aggregate acceptance and restart checks.
 * @details Use this test to decide whether one chain of contacts can reach every particle.
 * Callers supply positions and radii and decide whether to retain the stage. Pair distances use
 * the supplied coordinates directly.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#pragma once

class vec3;

/// @brief Particle connectivity in aggregate acceptance and restart checks.
/// @ingroup decco_utilities
namespace connectivity {

/**
 * @brief Checks whether every particle belongs to one connected component.
 * @details A pair is adjacent when @f$d_{ij}<1.01(R_i+R_j)@f$. Equality fails the test.
 * A chain of contacts suffices. Distances use the supplied Cartesian positions directly.
 * @param[in] positions Borrowed particle centers [cm].
 * @param[in] radii Borrowed particle radii [cm], in the same order.
 * @param[in] count Number of particles in each array.
 * @pre Both arrays contain at least @p count entries and @p count is positive.
 * @retval true All particles are reachable from particle zero, including a singleton.
 * @retval false At least one particle is unreachable.
 * @warning A nonpositive count terminates execution through MPIsafe_exit().
 */
bool is_connected(const vec3* positions, const double* radii, int count);

} // namespace connectivity
