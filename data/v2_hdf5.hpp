#pragma once
#ifdef HDF5_ENABLE
#include "data_io.hpp"
#include <memory>
#include <string>

namespace decco::io {
std::unique_ptr<Reader> open_v2_hdf5(const std::string& path);
// Zero capacity selects extensible datasets. Positive capacity reserves frames.
std::unique_ptr<Writer> create_v2_hdf5(const std::string& path,
                                       std::size_t particles, std::size_t capacity = 0);
}
#endif
