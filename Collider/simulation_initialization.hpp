#pragma once
#include <string>
class Ball_group;

/// Simulation setup workflows. Owns no state; preserves existing allocation,
/// restart/file handling, calibration, and initialization order.
namespace simulation_initialization {
/// Dispatch a freshly configured state to its existing initialization workflow.
/// Caller parses input first; this helper does not re-read it. The optional stage
/// index is used only for aggregation. Retains the nonpositive-relax-index warning
/// and fatal exit for an unsupported simulation type. Not a reset/reinitialization API.
void initialize_configured(Ball_group& state, const std::string& path, int index = -1);
void relaxInit(Ball_group& state, const std::string path);
void colliderInit(Ball_group& state, const std::string path);
void aggregationInit(Ball_group& state, const std::string path, const int index);
void customInit(Ball_group& state);
/// Center multi-particle systems and initialize forces without resetting diagnostic totals.
void simInit_cond_and_center(Ball_group& state);
void sim_init_two_cluster(Ball_group& state, const std::string& path,
                          const std::string& projectileName,
                          const std::string& targetName);
}
