#pragma once

#include "data_io.hpp"
#include "../utilities/vec3.hpp"
#include <limits>

namespace decco::io {
constexpr std::size_t legacy_particle_width = 11;

// Legacy rows store spin before velocity. Column 6 is the derived spin magnitude.
inline ParticleState legacy_particle(const double* row, std::size_t id)
{
    const double group = row[10];
    if (!std::isfinite(group) || group < std::numeric_limits<int>::min() ||
        group > std::numeric_limits<int>::max() || std::trunc(group) != group)
        throw std::runtime_error("Invalid legacy group ID");
    return {id, static_cast<int>(group), {row[0],row[1],row[2]},
            {row[7],row[8],row[9]}, {row[3],row[4],row[5]}};
}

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
