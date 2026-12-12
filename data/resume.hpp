#pragma once
#include "data_io.hpp"
#include <memory>
#include <string>

namespace decco::io {
struct Boundary {
    std::size_t frames = 0;
    Step step = 0;
    double time = 0;
    std::uintmax_t trajectory_bytes = 0, energy_bytes = 0;
};

// Compare the saved state with the output before dropping an uncommitted tail.
inline void verify_boundary(const Reader& reader, const Boundary& b,
                            const Constants& constants, const Frame& expected)
{
    if (!b.frames || reader.frame_count() < b.frames ||
        reader.layout().particle_count != constants.size() ||
        expected.particles.size() != constants.size())
        throw std::runtime_error("Restart output dimensions differ");
    auto rows = reader.read_constants();
    auto frame = reader.read_frame(b.frames-1);
    if (frame.step != b.step || frame.time != b.time)
        throw std::runtime_error("Restart step or time mismatch");
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto& a = rows[i];
        const auto& c = constants[i];
        const auto& p = frame.particles[i];
        const auto& q = expected.particles[i];
        if (a.radius != c.radius || a.mass != c.mass ||
            a.moment_of_inertia != c.moment_of_inertia || p.group_id != q.group_id ||
            p.position != q.position || p.velocity != q.velocity ||
            p.angular_velocity != q.angular_velocity)
            throw std::runtime_error("Restart particle mismatch");
    }
}

std::unique_ptr<Writer> resume_csv(const std::string&, const Boundary&, const Constants&, const Frame&);
#ifdef HDF5_ENABLE
std::unique_ptr<Writer> resume_hdf5(const std::string&, const Boundary&, const Constants&, const Frame&);
#endif
}
