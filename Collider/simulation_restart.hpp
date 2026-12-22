#pragma once
#include "../data/data_io.hpp"
#include <memory>
#include <vector>

class Ball_group;

namespace simulation_restart {
using namespace decco::io;

// One buffer per integration run. Each rank counts saves, only rank zero
// holds snapshots. Discarding a partial batch leaves the last checkpoint valid.
class FrameBuffer {
public:
    explicit FrameBuffer(Writer* writer) : writer_(writer) {}
    FrameBuffer(const FrameBuffer&) = delete;
    FrameBuffer& operator=(const FrameBuffer&) = delete;
    void record(Ball_group& state, Step completed, const Energy& energy);

private:
    Writer* writer_;
    std::vector<Frame> pending_;
    int queued_ = 0;
};

// Call collectively on the CPU at a completed step. Only rank zero owns a
// writer. The first call writes constants. On failure stop and reopen.
void save(Ball_group& state, Step completed, Writer* writer,
          std::optional<Energy> energy = std::nullopt);

// All ranks supply the same trajectory path and original configuration.
// Restores state and RNG, returning an append writer on rank zero only.
// For a completed growth target, pass true to verify read-only and return no writer.
std::unique_ptr<Writer> resume(Ball_group& state, const std::string& trajectory,
                               bool completed = false);
}
