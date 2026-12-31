/**
 * @defgroup decco_stage_io Stage recording and continuation
 * @brief Connect CPU trajectories to output, recovery and stage acceptance.
 * @details See @ref decco_execution_guide for the order of collective calls.
 */
/**
 * @file simulation_io.hpp
 * @brief Coordinate particle recording, stage discovery and completion.
 * @ingroup decco_stage_io
 * @see @ref decco_execution_guide
 */
#pragma once
#include <string>
#include <vector>
#include <memory>
namespace decco::io { class Writer; }

class Ball_group;
namespace simulation_restart { class FrameBuffer; }

/// @ingroup decco_stage_io
/// @brief Connect simulation state to legacy buffers and v2 trajectory writers.
namespace simulation_io {
/// @ingroup decco_stage_io
/// @brief Flat legacy rows owned by the stage and indexed by the save counter.
struct LegacyBuffers {
    std::vector<double> particles; ///< Packed particle rows in simulation order.
    std::vector<double> energy; ///< Diagnostic rows for the same saves.
};

/// @brief Replace the legacy data handle using the stage counter and configured format.
void init_data(Ball_group& state, int counter);
/// @brief Serialize legacy stage metadata.
std::string get_data_info(Ball_group& state);
/// @brief Open legacy output and write constants before the initial frame.
void sim_init_write(Ball_group& state, int counter);
/// @brief Load legacy particle constants from the named input.
void loadConsts(Ball_group& state, const std::string& path, const std::string& filename);
/// @brief Import a snapshot for v2 input or use the legacy format loaders.
void loadSim(Ball_group& state, const std::string& path, const std::string& filename, bool verbose);
/// @brief Restore legacy attributes from serialized metadata.
void parse_meta_data(Ball_group& state, std::string metadata);
/// @brief Load a legacy CSV stage.
void loadDatafromCSV(Ball_group& state, std::string path, std::string file);
#ifdef HDF5_ENABLE
/// @brief Load a legacy HDF5 stage.
void loadDatafromH5(Ball_group& state, std::string path, std::string file);
#endif
/// @brief Scan legacy filenames for a restart index, filtering relaxation stages separately.
int check_restart(std::string folder, bool relax);
/// Record a particle at the current num_writes slot and add its diagnostics.
/// Requires initialized data/buffers and a valid particle index. Does not advance
/// motion, increment num_writes, clear diagnostics, or flush buffers.
void record_particle(Ball_group& state, int particle);
/// Record all particles in their original accumulation order. Caller handles
/// the write-step/rank guard and increments num_writes after recording.
void record_particles(Ball_group& state);
/// Record energy/momentum magnitudes in slot num_writes-1, after the particle
/// record count has been incremented. Does not clear the diagnostic accumulators.
void record_energy(Ball_group& state);

/// @brief Remove the canonical v2 trajectory suffix, preserving the directory and stage prefix.
std::string prefix(const std::string& path);
/// @brief Find a trajectory by numeric prefix, restricting the search to the requested stage family.
/// @param[in] folder Existing output directory.
/// @param[in] index Requested prefix, or a negative value for the largest match.
/// @param[in] relaxation Select only relaxation names when true, otherwise exclude them.
/// @return Selected path or an empty string when no stage matches.
/// @throws std::runtime_error Multiple trajectories share the selected prefix.
std::string find_stage(const std::string& folder, int index, bool relaxation = false);
/// @brief Detect the trajectory schema using the data reader.
bool is_v2(const std::string& path);
/// @brief Import constants and the last particle frame for initialization. Use resume_stage for continuation.
void load_snapshot(Ball_group& state, const std::string& path);

#ifndef GPU_ENABLE
/// @brief Select the CPU recording path for a trajectory.
enum class Output { legacy, v2 };
/// @brief Record one save on all ranks and clear the diagnostic sums.
/// @param[in,out] state Stage with diagnostics for the completed update.
/// @param[in] step Physical update index, including zero for a fresh v2 stage.
/// @param[in] output Schema used by the running trajectory.
/// @param[in,out] buffer Per-run queue used only for v2 saves.
void record_frame(Ball_group& state, unsigned long long step, Output output,
                  simulation_restart::FrameBuffer& buffer);
/// @brief Restore the stage collectively and check its canonical filename.
/// @param[in,out] state Configured stage receiving the checkpoint.
/// @param[in] path Trajectory paired with the restart file.
/// @param[in] completed Verify an accepted growth target read-only when true.
/// @return Append writer on rank zero for an unfinished stage, otherwise null.
std::unique_ptr<decco::io::Writer> resume_stage(Ball_group& state, const std::string& path, bool completed);

/// @brief Build the canonical v2 trajectory path from the stage configuration.
std::string output(const Ball_group& state);
/// @brief Own the writer through integration and finalize or reject the v2 stage.
/// @param[in,out] state Fresh or restored simulation state on each rank.
/// @param[in] writer Transfer the root append writer on resume. Pass null for a fresh run.
/// @return False after moving a disconnected growth candidate aside, true after marking completion.
bool run_stage(Ball_group& state, std::unique_ptr<decco::io::Writer> writer);
/// Production overload for a job with its physics already selected.
template<class Physics>
bool run_stage(Physics, Ball_group& state, std::unique_ptr<decco::io::Writer> writer);
#endif
}
