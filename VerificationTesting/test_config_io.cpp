// Regression coverage for the public Ball_group configuration and IO interface.
#include "../Collider/ball_group.hpp"
#include <cassert>
#include <fstream>
#include <iostream>

int main(int argc, char** argv)
{
    std::cout << "==============STARTING CONFIGURATION AND IO TESTS=============="<<std::endl;
    assert(argc == 3);
    const std::string folder = std::string(argv[1]) + "/";
    json input;
    std::ifstream(argv[2]) >> input;
    input["output_folder"] = folder;
    input["dataFormat"] = "csv";
    input["simType"] = "BCCA";
    input["symmetric"] = "false";
    input["radiiDistribution"] = "lognormal";
    input["M_range"] = "3:15";
    input["v_custom"] = "2.5";
    input["weld"] = "true";
    input["steps"] = 20;
    input["skip"] = 2;
    input["dt"] = 0.001;
    std::ofstream(folder + "input.json") << input;

    Ball_group source(2, false);
    source.parse_input_file(folder);
    assert(source.attrs.typeSim == BCCA && !source.attrs.symmetric);
    assert(source.attrs.radiiDistribution == logNorm);
    assert(source.attrs.M_min == 3 && source.attrs.M_max == 15);
    assert(source.attrs.v_custom == 2.5 && source.attrs.weld);
    assert(source.attrs.data_type == 1 && source.attrs.filetype == "csv");
    assert(!get_JKR(folder));
    assert(source.check_restart(folder) == 0);
    fs::create_directory(folder + "99_simData.csv"); // Directories are ignored.
    assert(source.check_restart(folder) == 0);

    Ball_group metadata;
    source.attrs.kin = 1.2345678901234567;
    source.attrs.kout = 9.876543210987654;
    metadata.parse_meta_data(source.get_data_info());
    assert(metadata.attrs.steps == source.attrs.steps);
    assert(metadata.attrs.skip == source.attrs.skip);
    assert(metadata.attrs.dt == source.attrs.dt);
    assert(metadata.attrs.kin == source.attrs.kin);
    assert(metadata.attrs.kout == source.attrs.kout);

    for (int i = 0; i < 2; ++i) {
        source.pos[i] = {double(i * 3), double(i), 0};
        source.vel[i] = {0, double(i + 1), 0};
        source.w[i] = {0, 0, double(i)};
        source.group[i] = i;
    }
    source.getMass();
    source.sim_init_write(0);
    assert(source.check_restart(folder) == 1);
    assert(source.check_restart(folder, true) == 0);
    assert(!Ball_group::getLastLine(folder, "0_simData.csv").empty());

    Ball_group loaded;
    loaded.parse_input_file(folder);
    loaded.loadSim(folder, "0_simData.csv", false);
    assert(loaded.attrs.num_particles == 2);
    assert(loaded.attrs.start_index == 1);
    assert(loaded.attrs.num_groups == 2);
    assert(loaded.rigid.pos.size() == 2);
    for (int i = 0; i < 2; ++i) {
        assert(loaded.R[i] == source.R[i]);
        assert(loaded.m[i] == source.m[i]);
        assert(loaded.moi[i] == source.moi[i]);
        assert(loaded.group[i] == source.group[i]);
        for (int k = 0; k < 3; ++k) {
            assert(loaded.pos[i][k] == source.pos[i][k]);
            assert(loaded.vel[i][k] == source.vel[i][k]);
            assert(loaded.w[i][k] == source.w[i][k]);
        }
    }
    std::ofstream(folder + "1_RELAXsimData.csv");
    assert(source.check_restart(folder, true) == 1);
    std::ofstream(folder + "timing.txt");
    assert(source.check_restart(folder) == 2);
    source.freeMemory();
    loaded.freeMemory();
    std::cout << "Configuration, metadata, CSV round-trip, welded loading, and restart checks passed.\n";
    std::cout << "==============END CONFIGURATION AND IO TESTS==============\n"<<std::endl;

}
