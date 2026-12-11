#include <cassert>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include "../data/DECCOData.hpp"

namespace {
using Row = std::vector<double>;

std::vector<std::string> lines(const std::string& path)
{
    std::ifstream input(path);
    assert(input);
    std::vector<std::string> result;
    std::string line;
    while (std::getline(input, line)) result.push_back(line);
    return result;
}

void csv(const std::string& dir)
{
    const std::string file = "2_simData.csv";
    DECCOData data(dir + file, 2);
    assert(data.getWidth("simData") == 22);
    assert(data.getWidth("constants") == 3);
    assert(data.getWidth("energy") == 6);
    Row constants{1,2,3,4,5,6};
    Row initial(22, 0);
    Row final{1,2,3,0,3,4,5,6,7,8,9, -1,-2,-3,3,4,0,5,-6,-7,-8,10};
    Row energy{0,1,2,3,4,5, 1,2,3,5,6,7};
    assert(data.Write(constants, "constants"));
    assert(data.Write(initial, "simData"));
    assert(data.Write(final, "simData"));
    assert(data.Write(energy, "energy"));

    const auto rows = lines(dir + file);
    assert(rows.size() == 3);
    assert(rows[0] == "x0,y0,z0,wx0,wy0,wz0,wmag0,vx0,vy0,vz0,bound0,"
                      "x1,y1,z1,wx1,wy1,wz1,wmag1,vx1,vy1,vz1,bound1");
    assert(rows[1] == "0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0");
    assert(rows[2] == "1,2,3,0,3,4,5,6,7,8,9,-1,-2,-3,3,4,0,5,-6,-7,-8,10");
    assert(lines(dir + "2_constants.csv") == std::vector<std::string>({"1,2,3","4,5,6"}));
    assert(lines(dir + "2_energy.csv") == std::vector<std::string>(
        {"Time,PE,KE,E,p,L","0,1,2,3,4,5","1,2,3,5,6,7"}));

    assert(CSVHandler::get_num_particles(dir, file) == 2);
    assert(CSVHandler::get_num_groups(dir, file) == 2);
    double radius[2], mass[2], inertia[2];
    CSVHandler::loadConsts(dir, file, radius, mass, inertia);
    vec3 pos[2], spin[2], vel[2];
    int group[2];
    CSVHandler::loadCSVSimData(dir, file, pos, spin, vel, group);
    for (int i = 0; i < 2; ++i) {
        assert(radius[i] == constants[3*i]);
        assert(mass[i] == constants[3*i+1]);
        assert(inertia[i] == constants[3*i+2]);
        assert(group[i] == final[11*i+10]);
        for (int k = 0; k < 3; ++k) {
            assert(pos[i][k] == final[11*i+k]);
            assert(spin[i][k] == final[11*i+3+k]);
            assert(vel[i][k] == final[11*i+7+k]);
        }
    }

    DECCOData relax(dir + "2_RELAXsimData.csv", 2);
    assert(relax.Write(initial, "simData"));
    assert(find_file_name(dir, 2) == dir + file);
    assert(find_file_name(dir, 2, true) == dir + "2_RELAXsimData.csv");
    assert(data.writeCheckpoint());
    assert(lines(dir + "2_checkpoint.txt").empty());
}

#ifdef HDF5_ENABLE
void hdf5(const std::string& path, int capacity)
{
    DECCOData data(path, 1, capacity);
    Row first{1,2,3,0,3,4,5,6,7,8,9};
    Row second{-1,-2,-3,3,4,0,5,-6,-7,-8,10};
    assert(data.Write(first, "simData"));
    assert(data.Write(second, "simData"));
    Row both = first;
    both.insert(both.end(), second.begin(), second.end());
    assert(data.Read("simData") == both);
    assert(data.Read("simData", false, 0) == first);
    assert(data.Read("simData", false, 1) == second);
    assert(data.ReadMetaData("simData") == data.genMetaData(0));
}
#endif
}

int main(int argc, char** argv)
{
    assert(argc == 2);
    const std::string dir = std::string(argv[1]) + "/";
    csv(dir);
    std::cout << "Legacy CSV and discovery checks passed\n";
#ifdef HDF5_ENABLE
    hdf5(dir + "1_data.h5", 2);
    hdf5(dir + "1_RELAXdata.h5", -1);
    std::cout << "Fixed and extensible HDF5 checks passed\n";
#else
    std::cout << "HDF5 checks skipped (CSV build)\n";
#endif
}
