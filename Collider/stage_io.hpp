#pragma once
#include <memory>
#include <string>
namespace decco::io { class Writer; }
class Ball_group;

namespace stage_io {
std::string prefix(const std::string& path);
// Look up a stage by particle count. A negative index selects the largest.
std::string find(const std::string& folder, int index, bool relaxation = false);
bool is_v2(const std::string& path);
void load_snapshot(Ball_group& state, const std::string& path);

#ifndef GPU_ENABLE
std::string output(const Ball_group& state);
// Own the writer through integration and finalize or reject the stage.
bool run_stage(Ball_group& state, std::unique_ptr<decco::io::Writer> writer);
#endif
}
