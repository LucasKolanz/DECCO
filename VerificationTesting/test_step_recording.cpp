#include "../Collider/ball_group.hpp"
#include "../Collider/simulation_io.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>

static void near(double value, double expected)
{
    assert(std::abs(value - expected) < 1e-12);
}

static void check(const std::string& folder, bool welded)
{

    Ball_group balls(1, false);
    balls.attrs.output_folder = folder;
    balls.attrs.data_type = 1;
    balls.attrs.filetype = "csv";
    balls.attrs.steps = 3;
    balls.attrs.skip = 1;
    balls.attrs.dt = 0;
    balls.attrs.weld = welded;
    balls.init_data(0);
    const int width = balls.data->getWidth("simData");
    const int energy_width = balls.data->getWidth("energy");
    balls.buffers.particles.assign(3 * width, -99);
    balls.buffers.energy.assign(3 * energy_width, -99);
    balls.attrs.num_writes = 1;
    balls.pos[0] = {1,0,0};
    balls.vel[0] = balls.velh[0] = {0,2,0};
    balls.w[0] = balls.wh[0] = {0,0,3};
    balls.acc[0] = balls.aacc[0] = {0,0,0};
    balls.group[0] = 0;
    if (welded) {
        balls.allocate_weld_group(1);
        balls.init_weld_vectors();
        balls.half_step_updates();
    }
    balls.KE = 10;
    balls.PE = 5;
    balls.mom = {1,0,0};
    balls.ang_mom = {0,1,0};
    balls.full_step_updates(false, 0);
    balls.full_step_updates(true, 1);
    assert(std::all_of(balls.buffers.particles.begin(), balls.buffers.particles.end(), [](double v){return v == -99;}));
    assert(balls.KE == 10 && balls.attrs.num_writes == 1);
    assert(balls.mom.x == 1 && balls.mom.y == 0 && balls.ang_mom.z == 0);
    balls.full_step_updates(true, 0);
    const double row[] = {1,0,0,0,0,3,3,0,2,0,0};
    for (int i = 0; i < 11; ++i) near(balls.buffers.particles[width+i], row[i]);
    for (int i = 0; i < width; ++i) {
        assert(balls.buffers.particles[i] == -99);
        assert(balls.buffers.particles[2*width+i] == -99);
    }
    near(balls.KE, 13.8);
    near(balls.mom.x, 1); near(balls.mom.y, 2); near(balls.mom.z, 0);
    near(balls.ang_mom.x, 0); near(balls.ang_mom.y, 1); near(balls.ang_mom.z, 3.2);
    assert(balls.PE == 5 && balls.attrs.num_writes == 1);
    for (double v : balls.buffers.particles) std::cout << v << '\n';
    std::cout << balls.KE << ' ' << balls.mom << ' ' << balls.ang_mom << '\n';


    const auto saved_buffer = balls.buffers.particles;
    if (!welded) balls.velh[0] = {0,4,0};
    balls.advance_velocities();
    if (!welded) near(balls.vel[0].y, 4);
    assert(balls.buffers.particles == saved_buffer);
    near(balls.KE, 13.8);
    balls.attrs.num_writes++;
    balls.attrs.simTimeElapsed = 0.25;
    simulation_io::record_energy(balls);
    const double energy[] = {0.25,5,13.8,18.8,std::sqrt(5.0),std::sqrt(11.24)};
    for (int i = 0; i < 6; ++i) near(balls.buffers.energy[energy_width+i], energy[i]);
    for (int i = 0; i < energy_width; ++i) {
        assert(balls.buffers.energy[i] == -99);
        assert(balls.buffers.energy[2*energy_width+i] == -99);
    }
    assert(balls.attrs.num_writes == 2);
    near(balls.KE, 13.8);
    balls.freeMemory();
}

int main(int argc, char** argv)
{
    std::cout << "==============STARTING STEP RECORDING TESTS=============="<<std::endl;
    assert(argc == 2);
    std::cout << std::setprecision(17);
    check(std::string(argv[1]) + "/", false);
    check(std::string(argv[1]) + "/", true);
    std::cout << "==============END STEP RECORDING TESTS==============\n"<<std::endl;
}
