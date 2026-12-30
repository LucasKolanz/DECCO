#include "../Collider/ball_group.hpp"
#include "../Collider/simulation_restart.hpp"
#include "../Collider/simulation_runner.hpp"
#include "../data/v2_csv.hpp"
#ifdef HDF5_ENABLE
#include "../data/v2_hdf5.hpp"
#endif
#include "../utilities/random_engine.hpp"
#include "../utilities/random_sampling.hpp"
#include <iostream>
#include "../utilities/MPI_utilities.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <fstream>
#include <cstring>
#include <sstream>
#include <limits>

namespace {
using namespace decco::io;
using simulation_restart::save;
using simulation_restart::resume;

template<class F> void fails(F f)
{
    try { f(); }
    catch (const std::runtime_error&) { return; }
    assert(false && "Expected restart failure");
}

void configure(Ball_group& s)
{
    auto& a = s.attrs;
    a.dt = 0.125;
    a.skip = 2;
    a.steps = 100;
    a.simTimeElapsed = 0;
    a.OMPthreads = 1;
    a.G = 0;
    a.interactions.vdw.hamaker_constant = 0;
    a.interactions.linear.sliding_friction = 0;
    a.interactions.linear.rolling_friction = 0;
    a.interactions.linear.loading_stiffness = 8;
    a.interactions.linear.unloading_stiffness = 4;
    a.interactions.vdw.min_effective_separation = 1;
    a.num_particles_added = 2;
    s.pos[1].x = 2.5;
    s.vel[0].x = 0.25;
    s.vel[1].x = -0.25;
    s.distances[0] = 2.5;
    s.acc[1].x = -0.5;
    s.aacc[0].z = 0.125;
}

void round_trip(const std::string& base, bool h5, std::size_t capacity)
{
    const auto path = base + (h5 ? "data.h5" : "trajectory.csv");
    Ball_group original(2, interactions::linear_vdw), restored;
    configure(original);
    original.attrs.dynamicTime = true;
    original.attrs.interactions.linear.coefficient_of_restitution = 0.375;
    original.attrs.interactions.linear.sliding_friction = 0.125;
    original.attrs.interactions.linear.rolling_friction = 0.0625;
    original.attrs.interactions.vdw.hamaker_constant = 0.25;
    original.attrs.density = 2.25;
    original.attrs.isConnectedFails = 2;
    random_engine::seed_generators(101);
    std::unique_ptr<Writer> writer;
    if (!getRank()) {
#ifdef HDF5_ENABLE
        if (h5) writer = create_v2_hdf5(path, 2, capacity);
        else
#endif
        writer = create_v2_csv(path, 2);
    }
    save(original, 0, writer.get());
    random_sampling::rand_vec3(1);
    original.attrs.simTimeElapsed = 0.25;
    original.velh[1].y = -3;
    original.wh[1].x = 4;
    save(original, 2, writer.get(), Energy{1,2,3,4,5});
    const auto expected = random_engine::random_gaussian();
    if (!getRank()) {
        // Preserve V1 widths independently of the reader. The tag precedes
        // eight stage fields and fourteen physics fields.
        {
            std::ifstream archive(base+"restart.csv");
            std::string line;
            for (const char* tag : {"DECCO_RESTART_V1", "output", "clock",
                                    "stage", "aggregate", "physics"}) {
                const bool read = bool(std::getline(archive, line));
                assert(read && line.rfind(std::string(tag)+",", 0) == 0);
                if (line.rfind("stage,", 0) == 0)
                    assert(std::count(line.begin(), line.end(), ',') == 8);
            }
            assert(std::count(line.begin(), line.end(), ',') == 14);
            // Verify V1 positions independently of the current reader.
            std::istringstream row(line);
            std::string field;
            std::getline(row, field, ',');
            for (int i = 1; i <= 14; ++i) {
                std::getline(row, field, ',');
                if (i == 8) continue; // Retired Boolean.
                const Step bits = std::stoull(field);
                double value;
                std::memcpy(&value, &bits, sizeof value);
                if (i == 1) assert(value == 8);
                if (i == 2) assert(value == 4);
                if (i == 4) assert(value == 0.25);
                if (i == 5) assert(value == 1);
                if (i == 6) assert(value == 0.125);
                if (i == 7) assert(value == 0.0625);
                if (i == 11) assert(value == 0.375);
            }
        }
        // A subsequent output reached disk but its checkpoint did not.
        Frame extra{4,0.5,{{0,0,{},{},{}},{1,0,{},{},{}}},std::nullopt};
        writer->append_frame(extra);
        writer->flush();
        writer.reset();
        if (!h5) {
            std::ofstream(path, std::ios::app) << "6,0.";
            std::ofstream(base+"energy.csv", std::ios::app) << "6,";
        }
        std::ofstream(base+"restart.csv.tmp") << "partial";
    }
    MPIsafe_barrier();
    random_engine::seed_generators(999);
    writer = resume(restored, path);
    assert(random_engine::random_gaussian() == expected);
    assert(restored.attrs.dynamicTime && restored.attrs.isConnectedFails == 2);
    assert(restored.attrs.interactions.linear.coefficient_of_restitution == 0.375 && restored.attrs.density == 2.25);
    assert(restored.attrs.interactions.linear.sliding_friction == 0.125);
    assert(restored.attrs.interactions.linear.rolling_friction == 0.0625);
    assert(restored.attrs.interactions.vdw.hamaker_constant == 0.25);
    assert(restored.attrs.start_step == 3 && restored.attrs.simTimeElapsed == 0.25);
    assert(restored.attrs.num_particles_added == 2 && restored.attrs.skip == 2);
    assert(restored.velh[1].y == -3 && restored.wh[1].x == 4);
    assert(restored.acc[1].x == -0.5 && restored.aacc[0].z == 0.125);
#ifndef GPU_ENABLE
    simulation_runner::step(original, 3, false);
    simulation_runner::step(restored, 3, false);
    for (int i=0; i<2; ++i) for (int k=0; k<3; ++k) {
        assert(original.pos[i][k] == restored.pos[i][k]);
        assert(original.vel[i][k] == restored.vel[i][k]);
        assert(original.w[i][k] == restored.w[i][k]);
    }
#endif
    restored.attrs.simTimeElapsed = 0.375;
    save(restored, 3, writer.get());
    if (!getRank()) {
        writer.reset();
        std::unique_ptr<Reader> reader;
#ifdef HDF5_ENABLE
        if (h5) reader = open_v2_hdf5(path);
        else
#endif
        reader = open_v2_csv(path);
        assert(reader->frame_count() == 3);
        assert(reader->read_frame(1).energy->total == 3);
        assert(reader->read_last_frame().step == 3);
        std::ofstream(base+"checkpoint.txt");
    }
    MPIsafe_barrier();
    fails([&]{ resume(restored,path); });
    if (!getRank()) {
        fs::remove(base+"checkpoint.txt");
        std::ofstream(base+"restart.csv", std::ios::app) << "damage";
    }
    MPIsafe_barrier();
    const auto before = random_engine::serialize_rng_state();
    fails([&]{ resume(restored,path); });
    assert(random_engine::serialize_rng_state() == before);
    assert(restored.attrs.simTimeElapsed == 0.375);
}

void contact_history(const std::string& path)
{
    Ball_group s(3, interactions::wada);
    configure(s);
    s.attrs.weld = true;
    s.allocate_weld_group(2);
    s.group[2] = 1;
    s.rigid.mass[1] = 3;
    s.rigid.offset_body[2].y = 4;
    s.rigid.moi_inv_body[1][2].x = 0.25;
    s.rigid.wh[0].z = -5;
    s.wada.q[1].x = 0.375;
    s.wada.reducedR[1] = 0.4;
    for (int i=0; i<3; ++i) {
        s.distances[i] = i%getSize() == getRank() ? i+1 : -1;
        s.wada.n_hats[2*i].x = i%getSize() == getRank() ? i+2 : -1;
        s.wada.n_hats[2*i+1].z = std::numeric_limits<double>::quiet_NaN();
    }
    const Step large = (Step{1} << 53) + 1;
    s.attrs.steps = large + 10;
    std::unique_ptr<Writer> writer;
    if (!getRank()) writer = create_v2_csv(path,3);
    save(s,large,writer.get());
    writer.reset();
    MPIsafe_barrier();
    Ball_group restored;
    fails([&]{ resume(restored,path); });
    restored.attrs.weld = true;
    fails([&]{ resume(restored,path); }); // Matching weld state, different contact model.
    restored.attrs.interactions.models = interactions::wada;
    writer = resume(restored,path);
    assert(restored.attrs.start_step == large+1);
    assert(restored.wada.q[1].x == 0.375 && restored.wada.reducedR[1] == 0.4);
    for (int i=0; i<3; ++i) {
        assert(restored.distances[i] == i+1 && restored.wada.n_hats[2*i].x == i+2);
        assert(std::isnan(restored.wada.n_hats[2*i+1].z));
    }
    assert(restored.rigid.mass[1] == 3 && restored.rigid.wh[0].z == -5);
    assert(restored.rigid.offset_body[2].y == 4);
    assert(restored.rigid.moi_inv_body[1][2].x == 0.25);
}
}

int main(int argc, char** argv)
{
#ifdef MPI_ENABLE
    MPI_Init(&argc,&argv);
#endif
    assert(argc == 2);
    const auto dir = std::string(argv[1]) + "/";
    round_trip(dir+"2_",false,0);
    contact_history(dir+"3_trajectory.csv");
#ifdef HDF5_ENABLE
    round_trip(dir+"fixed_2_",true,5);
    round_trip(dir+"extend_2_",true,0);
#endif
    MPIsafe_print(std::cout,"Restart checks passed\n");
#ifdef MPI_ENABLE
    MPI_Finalize();
#endif
}
