#include "../Collider/ball_group.hpp"
#include "../Collider/simulation_restart.hpp"
#include "../Collider/stage_io.hpp"
#include "../data/v2_csv.hpp"
#include "../utilities/Utils.hpp"
#ifdef HDF5_ENABLE
#include "../data/v2_hdf5.hpp"
#endif
#include <cassert>
#include <fstream>

#ifndef GPU_ENABLE
namespace {
using namespace decco::io;

void continuation(const std::string& folder, bool h5)
{
    if (!getRank()) fs::create_directories(folder);
    MPIsafe_barrier();
    const auto path = folder + (h5 ? "2_data.h5" : "2_trajectory.csv");
    Ball_group initial(2,false);
    auto& a = initial.attrs;
    a.typeSim = collider;
    a.output_folder = folder;
    a.v2 = true;
    a.data_type = h5 ? 0 : 1;
    a.dt = 0.125;
    a.skip = 2;
    a.steps = 6;
    a.simTimeElapsed = 0;
    a.Ha = a.u_r = a.u_s = a.G = 0;
    a.kin = 8;
    a.kout = 4;
    a.h_min = 1;
    a.num_particles_added = 2;
    initial.pos[1].x = initial.distances[0] = 5;
    initial.vel[0].x = 0.25;
    initial.group[1] = 1;
    seed_generators(101);
    std::unique_ptr<Writer> writer;
    if (!getRank()) {
#ifdef HDF5_ENABLE
        if (h5) writer = create_v2_hdf5(path,2);
        else
#endif
        writer = create_v2_csv(path,2);
    }
    simulation_restart::save(initial,0,writer.get(),Energy{});
    a.simTimeElapsed = 0.25;
    initial.pos[0].x = 0.0625;
    initial.distances[0] = 5 - initial.pos[0].x;
    simulation_restart::save(initial,2,writer.get(),Energy{});
    writer.reset();
    MPIsafe_barrier();
    Ball_group job;
    job.attrs.typeSim = collider;
    job.attrs.v2 = true;
    job.attrs.output_folder = folder;
    job.attrs.data_type = a.data_type;
    assert(stage_io::find(folder,-1) == path);
    assert(stage_io::find(folder,2,true).empty());
    stage_io::run(job,folder);
    assert(fs::exists(folder+"2_checkpoint.txt"));
    assert(job.attrs.simTimeElapsed == 0.625);
    stage_io::run(job,folder);
    std::unique_ptr<Reader> reader;
#ifdef HDF5_ENABLE
    if (h5) reader = open_v2_hdf5(path);
    else
#endif
    reader = open_v2_csv(path);
    assert(reader->frame_count() == 4);
    assert(reader->read_frame(2).step == 4);
    const auto last = reader->read_last_frame();
    assert(last.step == 5 && last.time == 0.625 && last.energy);
    assert(last.particles[0].position[0] == 0.15625);
    reader.reset();

    Ball_group restored;
    restored.attrs.typeSim = collider;
    auto closed = simulation_restart::resume(restored,path,true);
    assert(!closed && !restored.attrs.mid_sim_restart);
    Ball_group snapshot;
    stage_io::load_snapshot(snapshot,path);
    assert(snapshot.attrs.num_particles == 2 && snapshot.group[1] == 1);
    assert(snapshot.pos[0].x == restored.pos[0].x);
    assert(snapshot.m[1] == initial.m[1]);
}
}
#endif

int main(int argc, char** argv)
{
#ifdef MPI_ENABLE
    MPI_Init(&argc,&argv);
#endif
    assert(argc == 2);
#ifndef GPU_ENABLE
    continuation(std::string(argv[1])+"/csv/",false);
#ifdef HDF5_ENABLE
    continuation(std::string(argv[1])+"/h5/",true);
#endif
#endif
#ifdef MPI_ENABLE
    MPI_Finalize();
#endif
}
