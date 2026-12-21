#pragma once
#include "../data/data_io.hpp"
#include <memory>

class Ball_group;

namespace simulation_restart {
using namespace decco::io;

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
