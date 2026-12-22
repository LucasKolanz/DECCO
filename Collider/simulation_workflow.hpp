#pragma once
#include <string>

class Ball_group;

namespace simulation_workflow {
using StateCheck = void (*)(Ball_group&);

// Dispatch an already parsed job using the original input location.
void run(Ball_group& job, const std::string& location);
#ifndef GPU_ENABLE
// Run or resume a v2 job using the supplied parsed state.
void run_v2(Ball_group& state, const std::string& input, StateCheck check = nullptr);
#endif
}
