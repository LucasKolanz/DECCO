#pragma once
#include "data_io.hpp"
#include <memory>
#include <string>

namespace decco::io {
// Pass e.g. "300_trajectory.csv". Companions use the same prefix.
// One particle table per stage. Energy is optional per saved step.
std::unique_ptr<Reader> open_v2_csv(const std::string& trajectory);
std::unique_ptr<Writer> create_v2_csv(const std::string& trajectory, std::size_t particles);
}
