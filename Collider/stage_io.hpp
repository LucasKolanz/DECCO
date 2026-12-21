#pragma once
#include <string>
class Ball_group;

namespace stage_io {
// Look up a stage by particle count. A negative index selects the largest.
std::string find(const std::string& folder, int index, bool relaxation = false);
bool is_v2(const std::string& path);
void load_snapshot(Ball_group& state, const std::string& path);

#ifndef GPU_ENABLE
// Called with parsed input, before random initialization or projectile selection.
void run(Ball_group& state, const std::string& input, void (*check)(Ball_group&) = nullptr);
#endif
}
