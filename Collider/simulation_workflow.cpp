/**
 * @file simulation_workflow.cpp
 * @brief Select the job workflow, seed fresh runs and coordinate continuation.
 * @ingroup decco_simulation_setup
 * @see @ref decco_execution_guide
 */
#include "interactions/interaction_dispatch.hpp"
#include "simulation_workflow.hpp"
#include "simulation_runner.hpp"
#include "aggregate_growth.hpp"
#include "ball_group.hpp"
#include "simulation_initialization.hpp"
#include "simulation_config.hpp"
#include "../data/data_io.hpp"
#include "simulation_io.hpp"
#include <iostream>
#include "../utilities/random_engine.hpp"
#include "../external/json/single_include/nlohmann/json.hpp"
#include "../utilities/MPI_utilities.hpp"
#include <ctime>
#include <fstream>
#include <stdexcept>

namespace simulation_workflow {

int set_seed_from_input(const std::string& directory, const std::string& seed_file)
{
    const auto inputs = simulation_config::resolved_input(directory);
    const auto& requested = inputs.at("seed");
    int seed = requested == "default" ? static_cast<unsigned int>(std::time(nullptr))
                                      : requested.get<unsigned int>();
    // Time-based seeds can straddle a second boundary on different ranks.
    MPIsafe_bcast_int(seed, 0);
    if (getRank() == 0) {
        std::ofstream output(seed_file, std::ios::app);
        output << seed << '\n';
    }
    MPIsafe_print(std::cerr, "Writing seed '" + std::to_string(seed) + "' to " + seed_file + '\n');
    random_engine::seed_generators(seed);
    return seed;
}

namespace {
template<class Physics>
bool run_legacy(Physics physics, Ball_group& state, unsigned long long first)
{
#ifdef GPU_ENABLE
    return state.sim_looper(first);
#else
    return simulation_runner::run(physics, state, first);
#endif
}

template<class Physics>
void runCustom(Physics physics, std::string path)
{
    Ball_group O = Ball_group(path,-1);
    Physics::check_input(O.attrs.interactions.models);
    O.sim_init_write(O.attrs.num_particles);
    run_legacy(physics, O, 1);
    O.freeMemory();
}

template<class Physics>
void runCollider(Physics physics, std::string path, StateCheck check)
{
    Ball_group O = Ball_group(path);
    Physics::check_input(O.attrs.interactions.models);

    if (check) check(O);
    O.sim_init_write(O.attrs.num_particles);
    run_legacy(physics, O, O.attrs.start_step);
    O.freeMemory();
    return;
}

template<class Physics>
void runAggregation(Physics physics, std::string path, int num_balls, StateCheck check)
{
    int world_rank = getRank();

    Ball_group O = Ball_group(path);
    Physics::check_input(O.attrs.interactions.models);
    if (check) check(O);

    std::string message;
    message = "Asking for "+std::to_string(O.attrs.OMPthreads)+" threads.\n";
    MPIsafe_print(std::cerr,message);

    if  (!O.attrs.mid_sim_restart && O.attrs.typeSim != BAPA)
    {
        O.attrs.start_index = O.attrs.num_particles;
    }
    else if (O.attrs.mid_sim_restart && (O.attrs.typeSim == BCCA || O.attrs.typeSim == BPCA))
    {
        run_legacy(physics, O, O.attrs.start_step);
        O.attrs.start_index = O.attrs.num_particles;
    }

    int loop_counter = 0;
    const int max_loops = num_balls;

    while (O.attrs.num_particles < num_balls || loop_counter >= max_loops)
    {
        O = aggregate_growth::append_projectile(physics, O, O.attrs.typeSim);

        if (world_rank == 0)
        {
            O.sim_init_write(O.attrs.num_particles);
            std::cerr<<"Asking for "<<O.attrs.OMPthreads<<" thread(s)."<<std::endl;
        }

        bool success = run_legacy(physics, O, 1);
        if (!success)
        {
            O.data->deleteData();
            int isConnectedFails = O.attrs.isConnectedFails;
            O = Ball_group(path);
            Physics::check_input(O.attrs.interactions.models);
            if (check) check(O);
            O.attrs.isConnectedFails = isConnectedFails;
        }
        else
        {
            loop_counter++;
        }

        O.attrs.simTimeElapsed = 0;

    }

    if (loop_counter >= max_loops)
    {
        MPIsafe_print(std::cerr,"ERROR: Simulation hit maximum number of loops in runAggregation.");
        MPIsafe_exit(0);
    }

    return;
}

template<class Physics>
void runRelax(Physics physics, std::string path, StateCheck check)
{
    int world_rank = getRank();
    Ball_group O = Ball_group(path);
    Physics::check_input(O.attrs.interactions.models);
    if (check) check(O);

    if (world_rank == 0)
    {
        O.sim_init_write(O.attrs.relax_index);
    }
    run_legacy(physics, O, 1);
}

#ifndef GPU_ENABLE
template<class Physics>
void run_v2_job(Physics physics, Ball_group& s, const std::string& input, StateCheck check)
{
    auto& a = s.attrs;
    const bool growth = s.isAggregation();
    const bool relaxing = a.typeSim == relax;
    if (!a.v2 || a.output_folder.empty() || (relaxing && a.relax_index <= 0) ||
        (growth && a.N <= 0))
        throw std::runtime_error("Invalid v2 job configuration");
    if (a.output_folder.back() != '/') a.output_folder += '/';
    const auto folder = a.output_folder;
#ifndef HDF5_ENABLE
    if (!a.data_type) throw std::runtime_error("Rebuild with HDF5 or choose CSV");
#endif
    const auto path = simulation_io::find_stage(folder, relaxing ? a.relax_index : -1, relaxing);
    if (path.empty()) {
        a.seed = set_seed_from_input(input,folder+"seedFile.txt");
        simulation_initialization::initialize_configured(s,folder,-1);
        if (check && a.typeSim != custom) check(s);
        if (!growth || a.num_particles == a.N) {
            simulation_io::run_stage(physics, s,nullptr);
            return;
        }
    } else {
        if (!simulation_io::is_v2(path))
            throw std::runtime_error("Use a fresh v2 output folder or resume this job in legacy mode");
        if ((fs::path(path).extension() == ".csv") != (a.data_type == 1))
            throw std::runtime_error("Cannot switch formats during restart");
        const bool done = fs::exists(simulation_io::prefix(path)+"checkpoint.txt");
        const auto n = std::stoi(fs::path(path).filename().string());
        if (done && (!growth || n >= a.N)) return;
        const auto config = a;
        auto writer = simulation_io::resume_stage(s,path,done);
        if (a.num_particles != n)
            throw std::runtime_error("Restart does not match stage name");
        if (!done && !simulation_io::run_stage(physics, s,std::move(writer))) {
            // Rebuild the target but keep the draws consumed by the failed attempt.
            const auto rng = random_engine::serialize_rng_state();
            const int failures = a.isConnectedFails + 1;
            if (failures >= a.maxConnectedFails)
                throw std::runtime_error("Too many disconnected aggregates");
            Ball_group previous;
            previous.attrs = config;
            const auto prior = simulation_io::find_stage(folder,-1);
            if (prior.empty()) {
                previous.attrs.seed = a.seed;
                random_engine::seed_generators(a.seed);
                simulation_initialization::initialize_configured(previous,folder,-1);
            } else {
                simulation_io::resume_stage(previous,prior,true);
            }
            random_engine::restore_rng_state(rng);
            s = std::move(previous);
            a.isConnectedFails = failures;
        }
        if (!growth) return;
    }
    while (a.num_particles < a.N) {
        Ball_group target(s);
        target.attrs.start_index = a.num_particles;
        target.attrs.simTimeElapsed = 0;
        target.attrs.mid_sim_restart = false;
        auto candidate = aggregate_growth::append_projectile(physics, target, a.typeSim);
        if (candidate.attrs.num_particles <= a.num_particles)
            throw std::runtime_error("Growth stage did not add particles");
        candidate.attrs.simTimeElapsed = 0;
        if (simulation_io::run_stage(physics, candidate,nullptr)) s = std::move(candidate);
        else if (++a.isConnectedFails >= a.maxConnectedFails)
            throw std::runtime_error("Too many disconnected aggregates");
    }
}
#endif

template<class Physics>
void run_job(Physics physics, Ball_group& job, const std::string& location)
{
    auto& a = job.attrs;
    if (a.v2) {
#ifndef GPU_ENABLE
        run_v2_job(physics, job, location, simulation_config::validate_state);
        return;
#else
        throw std::runtime_error("v2 requires the CPU build");
#endif
    }
    a.seed = set_seed_from_input(location, a.output_folder + "seedFile.txt");
    switch (a.typeSim) {
    case collider:
        runCollider(physics, a.output_folder, simulation_config::validate_state);
        break;
    case BPCA:
    case BCCA:
    case BAPA:
        runAggregation(physics, a.output_folder, a.N, simulation_config::validate_state);
        break;
    case relax:
        runRelax(physics, a.output_folder, simulation_config::validate_state);
        break;
    case custom:
        runCustom(physics, a.output_folder);
        break;
    default:
        throw std::invalid_argument("Unknown simulation type");
    }
}
} // namespace

#ifndef GPU_ENABLE
void run_v2(Ball_group& state, const std::string& input, StateCheck check)
{
    interactions::dispatch(state.attrs.interactions.models, [&](auto physics) {
        run_v2_job(physics, state, input, check);
    });
}
#endif

void run(Ball_group& job, const std::string& location)
{
    interactions::dispatch(job.attrs.interactions.models, [&](auto physics) {
        run_job(physics, job, location);
    });
}
} // namespace simulation_workflow
