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
}
