/**
 * @file simulation_restart.hpp
 * @brief Collective CPU checkpoints for CSV and HDF5 trajectories.
 * @ingroup decco_stage_io
 * @details See @ref restart_interactions for wire versions and migration.
 * @see @ref decco_execution_guide
 */
#pragma once
#include "../data/data_io.hpp"
#include <memory>
#include <vector>

class Ball_group;

/// @ingroup decco_stage_io
/// @brief Coordinate rank-local state with the published v2 output boundary.
namespace simulation_restart {
using namespace decco::io;

/// @ingroup decco_stage_io
/// @brief Count saves on every rank and hold pending frames on rank zero.
/// @details Destruction discards pending frames. The final scheduled save commits them.
class FrameBuffer {
public:
    /// Borrow the stage writer for this run. Non-root ranks pass null.
    explicit FrameBuffer(Writer* writer) : writer_(writer) {}
    FrameBuffer(const FrameBuffer&) = delete;
    FrameBuffer& operator=(const FrameBuffer&) = delete;
    /// @brief Queue a snapshot or publish a batch collectively.
    /// @param[in,out] state Live stage with a positive output buffer size.
    /// @param[in] completed Update index at the current physical time.
    /// @param[in] energy Diagnostics for the frame on rank zero.
    /// @details Step zero, the final update and a full batch force a commit.
    void record(Ball_group& state, Step completed, const Energy& energy);

private:
    Writer* writer_; ///< Borrowed until the runner returns.
    std::vector<Frame> pending_; ///< Root snapshots preceding the live frame.
    int queued_ = 0; ///< Same count on every participating rank.
};

/// Call collectively on the CPU at a completed step. Only rank zero owns a
/// writer. The first call writes constants. On failure stop and reopen.
/// Writes DECCO_RESTART_V2 with interaction schema 1 and exact pair history.
void save(Ball_group& state, Step completed, Writer* writer,
          std::optional<Energy> energy = std::nullopt);

/// All ranks supply the same trajectory path and original configuration.
/// Restores state and RNG, returning an append writer on rank zero only.
/// For a completed growth target, pass true to verify read-only and return no writer.
/// Accepts V1 or V2. Keep the original input for missing V1 calibration fields.
/// @throws std::runtime_error for unknown versions or incompatible model selections.
std::unique_ptr<Writer> resume(Ball_group& state, const std::string& trajectory,
                               bool completed = false);
}
