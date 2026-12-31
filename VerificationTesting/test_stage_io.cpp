#include "../Collider/ball_group.hpp"
#include "../Collider/simulation_restart.hpp"
#include "../Collider/simulation_io.hpp"
#include "../Collider/simulation_workflow.hpp"
#include "../Collider/simulation_config.hpp"
#include "../utilities/json_io.hpp"
#include "../Collider/simulation_runner.hpp"
#include "../data/v2_csv.hpp"
#include "../utilities/random_engine.hpp"
#include "../utilities/MPI_utilities.hpp"
#ifdef HDF5_ENABLE
#include "../data/v2_hdf5.hpp"
#endif
#include <algorithm>
#include <cassert>
#include <cmath>
#include <fstream>

#ifndef GPU_ENABLE
namespace {
using namespace decco::io;

void continuation(const std::string& folder, bool h5, bool dry = false)
{
    if (!getRank()) fs::create_directories(folder);
    MPIsafe_barrier();
    const auto path = folder + (h5 ? "2_data.h5" : "2_trajectory.csv");
    Ball_group initial(2, dry ? interactions::linear_none : interactions::linear_vdw);
    auto& a = initial.attrs;
    a.typeSim = collider;
    a.output_folder = folder;
    a.v2 = true;
    a.data_type = h5 ? 0 : 1;
    a.dt = 0.125;
    a.skip = 2;
    a.steps = 6;
    a.simTimeElapsed = 0;
    a.G = 0;
    a.interactions.vdw.hamaker_constant = dry ? 10 : 0;
    a.interactions.linear.sliding_friction = 0;
    a.interactions.linear.rolling_friction = 0;
    a.interactions.linear.loading_stiffness = 8;
    a.interactions.linear.unloading_stiffness = 4;
    a.interactions.vdw.min_effective_separation = 1;
    a.num_particles_added = 2;
    initial.pos[1].x = initial.distances[0] = 5;
    initial.vel[0].x = 0.25;
    initial.group[1] = 1;
    random_engine::seed_generators(101);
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
    // Resume from a job predating outputBufferFrames, in either storage format.
    if (!getRank()) {
        const nlohmann::json input = {{"simType", "collider"}, {"output_folder", folder},
            {"dataSchema", "v2"}, {"dataFormat", h5 ? "h5" : "csv"},
            {"contactModel", "linearHysteretic"}, {"attractionModel", dry ? "none" : "vdw"}, {"weld", false}};
        std::ofstream(folder+"input.json") << input;
    }
    MPIsafe_barrier();
    Ball_group job;
    simulation_config::parse_input_file(job.attrs, folder, true);
    assert(job.attrs.output_buffer_frames > 0 && job.attrs.data_type == a.data_type);
    assert(simulation_io::find_stage(folder,-1) == path);
    assert(simulation_io::find_stage(folder,2,true).empty());
    simulation_workflow::run_v2(job,folder);
    assert(fs::exists(folder+"2_checkpoint.txt"));
    assert(job.attrs.simTimeElapsed == 0.625);
    simulation_workflow::run_v2(job,folder);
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
    restored.attrs.interactions.models = a.interactions.models;
    restored.attrs.typeSim = collider;
    auto closed = simulation_restart::resume(restored,path,true);
    assert(!closed && !restored.attrs.mid_sim_restart);
    Ball_group snapshot;
    simulation_io::load_snapshot(snapshot,path);
    assert(snapshot.attrs.num_particles == 2 && snapshot.group[1] == 1);
    assert(snapshot.pos[0].x == restored.pos[0].x);
    assert(snapshot.m[1] == initial.m[1]);
    assert(snapshot.wada.matches(0, 0));

    // Import the same saved linear particles into a fresh Wada collision.
    Ball_group adhesive;
    adhesive.attrs.interactions.models = interactions::wada;
    adhesive.attrs.interactions.wada.material = quartz;
    simulation_io::load_snapshot(adhesive, path);
    assert(adhesive.wada.matches(2, 1));
    assert(adhesive.wada.density[0] == quartz_mat.density);
    assert(adhesive.wada.a0[0] > 0);
    assert(adhesive.R[1] == initial.R[1] && adhesive.m[1] == initial.m[1]);
    assert(adhesive.moi[1] == initial.moi[1]);
}

constexpr Step cadence = 2;
// Legacy writes full batches of ten saves. Step 41 exercises the extra v2 save.
constexpr Step final_step = 41;
constexpr Step split_step = 24;
constexpr double timestep = 1.0/128;

void equivalent(double lhs, double rhs)
{
    assert(std::isfinite(lhs) && std::isfinite(rhs));
    assert(std::abs(lhs-rhs) <= 1e-13 * std::max({1.0,std::abs(lhs),std::abs(rhs)}));
}

void compare_frames(const Frame& lhs, const Frame& rhs)
{
    assert(lhs.time && rhs.time && lhs.energy && rhs.energy);
    equivalent(*lhs.time,*rhs.time);
    const auto& a = *lhs.energy;
    const auto& b = *rhs.energy;
    equivalent(a.potential,b.potential);
    equivalent(a.kinetic,b.kinetic);
    equivalent(a.total,b.total);
    equivalent(a.momentum_magnitude,b.momentum_magnitude);
    equivalent(a.angular_momentum_magnitude,b.angular_momentum_magnitude);
    assert(lhs.particles.size() == rhs.particles.size());
    for (std::size_t i=0; i<lhs.particles.size(); ++i) {
        const auto& p = lhs.particles[i];
        const auto& q = rhs.particles[i];
        assert(p.particle_id == q.particle_id && p.group_id == q.group_id);
        for (int k=0; k<3; ++k) {
            equivalent(p.position[k],q.position[k]);
            equivalent(p.velocity[k],q.velocity[k]);
            equivalent(p.angular_velocity[k],q.angular_velocity[k]);
        }
    }
}

Energy diagnostics(const Ball_group& s)
{
    return {s.PE,s.KE,s.PE+s.KE,s.mom.norm(),s.ang_mom.norm()};
}

void clear_diagnostics(Ball_group& s)
{
    s.PE = s.KE = 0;
    s.mom = s.ang_mom = vec3{};
    s.attrs.num_writes = 0;
}

// Use exactly the same initialized contact and motion state for each path.
Ball_group collision()
{
    Ball_group state(2, interactions::linear_vdw);
    auto& a = state.attrs;
    a.typeSim = collider;
    a.dt = timestep;
    a.skip = cadence;
    a.steps = final_step+1;
    a.simTimeSeconds = final_step*timestep;
    a.timeResolution = cadence*timestep;
    a.simTimeElapsed = 0;
    a.OMPthreads = 1;
    a.num_particles_added = 2;
    a.G = 0;
    a.interactions.vdw.hamaker_constant = 0;
    a.interactions.linear.sliding_friction = 0;
    a.interactions.linear.rolling_friction = 0;
    a.interactions.linear.loading_stiffness = 8;
    a.interactions.linear.unloading_stiffness = 4;
    a.interactions.vdw.min_effective_separation = 0.01;
    state.R[0] = state.R[1] = 1;
    state.m[0] = state.m[1] = 1;
    state.moi[0] = state.moi[1] = 0.4;
    state.pos[1].x = state.distances[0] = 2.125;
    state.vel[0].x = 0.5;
    state.vel[1].x = -0.5;
    state.w[0].z = 0.25;
    state.group[0] = 0;
    state.group[1] = 1;
    state.KE = 0.25 + 0.5*state.moi[0]*0.25*0.25;
    state.ang_mom.z = state.moi[0]*0.25;
    return state;
}

void v2_comparison_run(const std::string& folder, Format format, Step boundary, simType mode = collider)
{
    fs::create_directories(folder);
    const auto path = folder + trajectory_name({format,Schema::v2,2}, mode == relax);
    auto state = collision();
    state.attrs.typeSim = mode;
    state.attrs.relax_index = mode == relax ? 2 : 0;
    state.attrs.N = 2;
    state.attrs.v2 = true;
    state.attrs.data_type = format == Format::csv ? 1 : 0;
    state.attrs.output_folder = folder;
    random_engine::seed_generators(121);
    random_engine::random_gaussian(); // Check restoration after advancing the generator.
    auto writer = create_trajectory(path,{format,Schema::v2,2});
    const auto expected_rng = random_engine::serialize_rng_state();
    state.attrs.output_buffer_frames = 4;
    {
        simulation_restart::FrameBuffer buffer(writer.get());
        buffer.record(state, 0, diagnostics(state));
        clear_diagnostics(state);
        assert(writer->frames_written() == 1);
        // Interrupt with a frame in memory beyond the last committed save.
        for (Step step=1; step<=boundary+cadence; ++step) {
            const bool save = step % cadence == 0;
            simulation_runner::step(state,static_cast<int>(step),save);
            state.attrs.simTimeElapsed += timestep;
            if (save) {
                if (step > boundary) random_engine::random_gaussian();
                buffer.record(state,step,diagnostics(state));
                clear_diagnostics(state);
                const auto committed = (step / cadence / 4) * 4;
                assert(writer->frames_written() == 1 + committed);
            }
        }
    }
    writer.reset();
    assert(open_trajectory(path)->read_last_frame().step == boundary);
    random_engine::seed_generators(999);
    Ball_group resumed;
    resumed.attrs = state.attrs;
    resumed.attrs.allocated = false;
    resumed.attrs.output_buffer_frames = 10;
    simulation_workflow::run_v2(resumed,folder);
    assert(random_engine::serialize_rng_state() == expected_rng);
}

// The two-particle fixture represents the last stage of a growth job.
// Compare the production runner against a checkpoint taken during contact.
void restart_equivalence(const std::string& root, Format format, simType mode)
{
    const auto full = root + "continuous/";
    const auto split = root + "interrupted/";
    fs::create_directories(full);
    auto reference = collision();
    auto& a = reference.attrs;
    a.typeSim = mode;
    a.N = 2;
    a.relax_index = mode == relax ? 2 : 0;
    a.v2 = true;
    a.output_buffer_frames = 1;
    a.output_folder = full;
    a.data_type = format == Format::csv ? 1 : 0;
    random_engine::seed_generators(121);
    random_engine::random_gaussian();
    const bool accepted = simulation_io::run_stage(reference, nullptr);
    assert(accepted);
    const auto expected_rng = random_engine::serialize_rng_state();
    const auto next_draw = random_engine::random_gaussian();
    v2_comparison_run(split, format, split_step, mode);
    assert(random_engine::serialize_rng_state() == expected_rng);
    assert(random_engine::random_gaussian() == next_draw);

    const auto name = trajectory_name({format, Schema::v2, 2}, mode == relax);
    for (const auto& folder : {full, split}) {
        assert(simulation_io::find_stage(folder, 2, mode == relax) == folder + name);
        assert(simulation_io::find_stage(folder, 2, mode != relax).empty());
        assert(fs::exists(simulation_io::prefix(folder + name) + "checkpoint.txt"));
    }
    auto baseline = open_trajectory(full + name);
    auto resumed = open_trajectory(split + name);
    assert(baseline->frame_count() == final_step / cadence + 2);
    assert(resumed->frame_count() == baseline->frame_count());
    for (std::size_t i = 0; i < baseline->frame_count(); ++i) {
        const auto lhs = baseline->read_frame(i);
        const auto rhs = resumed->read_frame(i);
        const Step step = std::min<Step>(i * cadence, final_step);
        assert(lhs.step == step && rhs.step == step);
        compare_frames(lhs, rhs);
        equivalent(*lhs.time, step * timestep);
        if (step == split_step) assert(lhs.energy->potential > 0);
    }
    baseline.reset();
    resumed.reset();

    // A completed attempt must be safe to submit again.
    Ball_group finished;
    finished.attrs.typeSim = mode;
    finished.attrs.N = 2;
    finished.attrs.relax_index = a.relax_index;
    finished.attrs.output_folder = split;
    finished.attrs.v2 = true;
    finished.attrs.data_type = a.data_type;
    const auto before = random_engine::serialize_rng_state();
    simulation_workflow::run_v2(finished, split);
    assert(random_engine::serialize_rng_state() == before);
    assert(open_trajectory(split + name)->frame_count() == final_step / cadence + 2);

    // Validate the final restart itself, including the state used by the next force step.
    simulation_io::resume_stage(finished, split + name, true);
    assert(random_engine::serialize_rng_state() == expected_rng);
    equivalent(finished.attrs.simTimeElapsed, final_step * timestep);
    equivalent(finished.distances[0], reference.distances[0]);
    for (int i = 0; i < 2; ++i) {
        for (int k = 0; k < 3; ++k) {
            equivalent(finished.acc[i][k], reference.acc[i][k]);
            equivalent(finished.aacc[i][k], reference.aacc[i][k]);
        }
    }
}

// Exercise fresh starts directly. The continuation fixture above enters
// through stage_io with an existing restart and must never repeat step zero.
void fresh_cadence(const std::string& root, Format format, bool debug, Step steps)
{
    const auto folder = root + (debug ? "debug/" : "initial_only/");
    fs::create_directories(folder);
    const Layout layout{format,Schema::v2,2};
    const auto path = folder + trajectory_name(layout);
    auto state = collision();
    auto& a = state.attrs;
    a.v2 = true;
    a.data_type = format == Format::csv ? 1 : 0;
    a.output_folder = folder;
    a.output_buffer_frames = 3;
    a.debug = debug;
    a.steps = steps;
    a.skip = 3;
    random_engine::seed_generators(101);
    auto writer = create_trajectory(path,layout);
    simulation_runner::run_v2(state,writer.get());
    writer.reset();
    auto reader = open_trajectory(path);
    assert(reader->frame_count() == steps);
    for (Step i=0; i<steps; ++i) {
        const auto frame = reader->read_frame(i);
        assert(frame.step == i && frame.time && frame.energy);
        equivalent(*frame.time,i*timestep);
        equivalent(frame.particles[0].position[0],0.5*i*timestep);
    }
    equivalent(a.simTimeElapsed,(steps-1)*timestep);
    assert(a.num_writes == 0);
    equivalent(state.KE,0);
    equivalent(state.PE,0);
}

void compare_schemas(const std::string& folder, Format format)
{
    restart_equivalence(folder+"collision/",format,collider);
    restart_equivalence(folder+"relax/",format,relax);
    restart_equivalence(folder+"BPCA/",format,BPCA);
    restart_equivalence(folder+"BCCA/",format,BCCA);
    fresh_cadence(folder,format,false,1);
    fresh_cadence(folder,format,true,6);
    const auto dir = folder + "legacy/";
    fs::create_directories(dir);
    auto state = collision();
    state.attrs.output_folder = dir;
    state.attrs.data_type = format == Format::csv ? 1 : 0;
    state.sim_init_write(2);
    const bool completed = simulation_runner::run(state,1);
    assert(completed);
    state.freeMemory();
    v2_comparison_run(folder+"from_zero/",format,0);
    v2_comparison_run(folder+"resumed/",format,split_step);

    auto legacy = open_trajectory(dir+trajectory_name({format,Schema::legacy,2}));
    const auto name = trajectory_name({format,Schema::v2,2});
    auto baseline = open_trajectory(folder+"from_zero/"+name);
    auto resumed = open_trajectory(folder+"resumed/"+name);
    const auto regular_saves = final_step/cadence+1;
    assert(legacy->frame_count() == regular_saves);
    assert(baseline->frame_count() == regular_saves+1);
    assert(resumed->frame_count() == baseline->frame_count());
    const auto constants = baseline->read_constants();
    for (auto* reader : {legacy.get(),resumed.get()}) {
        const auto actual = reader->read_constants();
        assert(actual.size() == constants.size());
        for (std::size_t i=0; i<constants.size(); ++i) {
            assert(actual[i].particle_id == constants[i].particle_id);
            equivalent(actual[i].radius,constants[i].radius);
            equivalent(actual[i].mass,constants[i].mass);
            equivalent(actual[i].moment_of_inertia,constants[i].moment_of_inertia);
        }
    }
    bool saw_contact = false;
    for (std::size_t i=0; i<baseline->frame_count(); ++i) {
        const auto fresh = baseline->read_frame(i);
        const auto again = resumed->read_frame(i);
        const auto step = i<regular_saves ? i*cadence : final_step;
        assert(fresh.step == step && again.step == step);
        compare_frames(fresh,again);
        if (step == split_step) assert(fresh.energy->potential > 0);
        if (i<regular_saves) {
            const auto old = legacy->read_frame(i);
            compare_frames(old,fresh);
            saw_contact |= fresh.energy->potential > 0;
        }
    }
    assert(saw_contact);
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
    continuation(std::string(argv[1])+"/dry/",false,true);
    if (getSize() == 1) compare_schemas(std::string(argv[1])+"/csv/",Format::csv);
#ifdef HDF5_ENABLE
    continuation(std::string(argv[1])+"/h5/",true);
    if (getSize() == 1) compare_schemas(std::string(argv[1])+"/h5/",Format::hdf5);
#endif
#endif
#ifdef MPI_ENABLE
    MPI_Finalize();
#endif
}
