#pragma once
#include <string>
#include <vector>
#include <memory>
namespace decco::io { class Writer; }

class Ball_group;
namespace simulation_restart { class FrameBuffer; }

namespace simulation_io {
struct LegacyBuffers {
    std::vector<double> particles;
    std::vector<double> energy;
};

void init_data(Ball_group& state, int counter);
std::string get_data_info(Ball_group& state);
void sim_init_write(Ball_group& state, int counter);
void loadConsts(Ball_group& state, const std::string& path, const std::string& filename);
void loadSim(Ball_group& state, const std::string& path, const std::string& filename, bool verbose);
void parse_meta_data(Ball_group& state, std::string metadata);
void loadDatafromCSV(Ball_group& state, std::string path, std::string file);
#ifdef HDF5_ENABLE
void loadDatafromH5(Ball_group& state, std::string path, std::string file);
#endif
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

std::string prefix(const std::string& path);
// Look up a stage by particle count. A negative index selects the largest.
std::string find_stage(const std::string& folder, int index, bool relaxation = false);
bool is_v2(const std::string& path);
void load_snapshot(Ball_group& state, const std::string& path);

#ifndef GPU_ENABLE
enum class Output { legacy, v2 };
void record_frame(Ball_group& state, unsigned long long step, Output output,
                  simulation_restart::FrameBuffer& buffer);
std::unique_ptr<decco::io::Writer> resume_stage(Ball_group& state, const std::string& path, bool completed);

std::string output(const Ball_group& state);
// Own the writer through integration and finalize or reject the stage.
bool run_stage(Ball_group& state, std::unique_ptr<decco::io::Writer> writer);
/// Production overload for a job with its physics already selected.
template<class Physics>
bool run_stage(Physics, Ball_group& state, std::unique_ptr<decco::io::Writer> writer);
#endif
}
