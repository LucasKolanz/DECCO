/**
 * @file resume.hpp
 * @brief Validates the last checkpointed v2 frame before reopening output.
 * @details Collider restores the simulation in temporary storage. The data layer checks that the
 * recorded step, time, constants and particle state identify the same save on disk before allowing
 * output to continue.
 * @see @ref decco_data_guide
 * @ingroup decco_data
 */

#pragma once
#include "data_io.hpp"
#include <memory>
#include <string>

namespace decco::io {
/// @brief Identifies the trajectory prefix covered by one Collider restart record.
struct Boundary {
    std::size_t frames = 0; ///< Number of retained frames, including the checkpointed frame.
    Step step = 0; ///< Last retained integration step.
    double time = 0; ///< Elapsed time at that step [s].
    std::uintmax_t trajectory_bytes = 0, ///< Trajectory CSV length including header [bytes].
                   energy_bytes = 0; ///< Energy CSV length including header [bytes].
};

/**
 * @brief Checks the retained frame against the simulation restart state.
 * @param[in] reader Existing v2 output with at least the retained prefix.
 * @param[in] b Expected frame count, step and time.
 * @param[in] constants Expected intrinsic properties in particle order.
 * @param[in] expected Expected particle state in the same order.
 * @details Compares the saved clock against @p b and particle values exactly. Energy is outside this check.
 * @throws std::runtime_error If dimensions, clock, constants or particle states disagree.
 */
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

/**
 * @brief Reopens v2 CSV output for continued integration.
 * @details Arguments in order are the trajectory path, checkpoint boundary, constants and expected frame.
 * @return A writer ready for steps beyond the retained step.
 * @warning Truncates trajectory and energy files to the saved byte lengths after validation.
 * @see verify_boundary()
 */
std::unique_ptr<Writer> resume_csv(const std::string&, const Boundary&, const Constants&, const Frame&);
#ifdef HDF5_ENABLE
/**
 * @brief Reopens v2 HDF5 output for continued integration.
 * @details Arguments in order are the trajectory path, checkpoint boundary, constants and expected frame.
 * @return A writer ready for steps beyond the retained step.
 * @warning Resets frame_count after validation. Later rows can remain physically allocated.
 * @see verify_boundary()
 */
std::unique_ptr<Writer> resume_hdf5(const std::string&, const Boundary&, const Constants&, const Frame&);
#endif
}
