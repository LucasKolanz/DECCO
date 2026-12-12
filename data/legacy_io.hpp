#pragma once

#include "data_io.hpp"
#include <memory>
#include <string>

namespace decco::io {

// Pass a legacy trajectory path (e.g. 300_simData.csv or 300_data.h5).
// CSV companions share the trajectory prefix, including RELAX when present.
std::unique_ptr<Reader> open_legacy(const std::string& path);

struct LegacyOptions {
    std::size_t capacity = 0;  // HDF5 only. Zero selects extensible datasets.
    std::string sim_info;      // Optional legacy constants attribute.
};

// Creates fresh output. Existing output is never intentionally truncated.
// Supply time and energy together for every frame, or omit both throughout.
// Legacy files have no step field. An input step is used only for validation.
std::unique_ptr<Writer> create_legacy(const std::string& path,
                                      std::size_t particles,
                                      LegacyOptions options = {});

} // namespace decco::io
