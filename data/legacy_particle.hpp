/**
 * @file legacy_particle.hpp
 * @brief Decodes packed legacy particle records into Cartesian state.
 * @details The frame reader and the older array loaders share this decoder. Record position
 * supplies the particle ID. The final numeric column carries the group label and needs an integer
 * range check before conversion.
 * @see @ref decco_data_guide
 * @ingroup decco_data
 */

#pragma once

#include "data_io.hpp"
#include "../utilities/vec3.hpp"
#include <limits>

namespace decco::io {
/// @brief Number of doubles per legacy particle, including spin magnitude and group label.
constexpr std::size_t legacy_particle_width = 11;

/**
 * @brief Decodes one packed particle, skipping its redundant spin magnitude.
 * @param[in] row Borrowed array of at least 11 doubles starting at the particle x coordinate.
 * @param[in] id Particle index implied by the record position.
 * @return State with linear velocity before angular velocity.
 * @throws std::runtime_error If the group value cannot represent an integer ID.
 */
inline ParticleState legacy_particle(const double* row, std::size_t id)
{
    const double group = row[10];
    if (!std::isfinite(group) || group < std::numeric_limits<int>::min() ||
        group > std::numeric_limits<int>::max() || std::trunc(group) != group)
        throw std::runtime_error("Invalid legacy group ID");
    return {id, static_cast<int>(group), {row[0],row[1],row[2]},
            {row[7],row[8],row[9]}, {row[3],row[4],row[5]}};
}

/**
 * @brief Splits a complete legacy frame into caller-owned arrays.
 * @param[in] row Packed records in particle order.
 * @param[in] count Number of particles.
 * @param[out] pos Particle centers [cm].
 * @param[out] spin Angular velocities [rad/s].
 * @param[out] vel Linear velocities [cm/s].
 * @param[out] group Integer group labels.
 * @pre Each output array has room for at least @p count entries.
 * @throws std::runtime_error For an incorrect width or invalid group label.
 */
inline void unpack_legacy(const std::vector<double>& row, std::size_t count,
                          vec3* pos, vec3* spin, vec3* vel, int* group)
{
    if (row.size() % legacy_particle_width || row.size()/legacy_particle_width != count)
        throw std::runtime_error("Unexpected legacy trajectory width");
    for (std::size_t i = 0; i < count; ++i) {
        const auto p = legacy_particle(row.data()+i*legacy_particle_width, i);
        for (int k = 0; k < 3; ++k) {
            pos[i][k] = p.position[k];
            spin[i][k] = p.angular_velocity[k];
            vel[i][k] = p.velocity[k];
        }
        group[i] = p.group_id;
    }
}
} // namespace decco::io
