#pragma once
#include <string>

class Ball_group;

/// File loading, output initialization, metadata, and restart discovery.
/// State and DECCOData ownership remain with Ball_group during this first stage.
/// Existing Ball_group methods delegate here to preserve their public interface.
namespace simulation_io {
void init_data(Ball_group& state, int counter);
std::string get_data_info(Ball_group& state);
void sim_init_write(Ball_group& state, int counter);
void parseSimData(Ball_group& state, std::string line);
void loadConsts(Ball_group& state, const std::string& path, const std::string& filename);
std::string getLastLine(const std::string& path, const std::string& filename);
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
}
