#include "simulation_workflow.hpp"
#include "ball_group.hpp"
#include "simulation_initialization.hpp"
#include "simulation_restart.hpp"
#include "simulation_io.hpp"
#include "../utilities/Utils.hpp"
#include <stdexcept>

namespace simulation_workflow {
namespace {
void runCustom(std::string path)
{
    Ball_group O = Ball_group(path,-1);
    O.sim_init_write(O.attrs.num_particles);
    O.sim_looper(1);
    O.freeMemory();
}

void runCollider(std::string path, StateCheck check)
{
    Ball_group O = Ball_group(path);

    if (check) check(O);
    O.sim_init_write(O.attrs.num_particles);
    O.sim_looper(O.attrs.start_step);
    O.freeMemory();
    return;
}

void runAggregation(std::string path, int num_balls, StateCheck check)
{
    int world_rank = getRank();

    Ball_group O = Ball_group(path);
    if (check) check(O);

    std::string message;
    message = "Asking for "+std::to_string(O.get_num_threads())+" threads.\n";
    MPIsafe_print(std::cerr,message);

    if  (!O.attrs.mid_sim_restart && O.attrs.typeSim != BAPA)
    {
        O.attrs.start_index = O.attrs.num_particles;
    }
    else if (O.attrs.mid_sim_restart && (O.attrs.typeSim == BCCA || O.attrs.typeSim == BPCA))
    {
        O.sim_looper(O.attrs.start_step);
        O.attrs.start_index = O.attrs.num_particles;
    }

    int loop_counter = 0;
    const int max_loops = num_balls;

    while (O.attrs.num_particles < num_balls || loop_counter >= max_loops)
    {
        O = O.add_projectile(O.attrs.typeSim);

        if (world_rank == 0)
        {
            O.sim_init_write(O.attrs.num_particles);
            std::cerr<<"Asking for "<<O.get_num_threads()<<" thread(s)."<<std::endl;
        }

        bool success = O.sim_looper(1);
        if (!success)
        {
            O.data->deleteData();
            int isConnectedFails = O.attrs.isConnectedFails;
            O = Ball_group(path);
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

void runRelax(std::string path, StateCheck check)
{
    int world_rank = getRank();
    Ball_group O = Ball_group(path);
    if (check) check(O);

    if (world_rank == 0)
    {
        O.sim_init_write(O.attrs.relax_index);
    }
    O.sim_looper(1);
}

} // namespace

#ifndef GPU_ENABLE
void run_v2(Ball_group& s, const std::string& input, StateCheck check)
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
            simulation_io::run_stage(s,nullptr);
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
        if (!done && !simulation_io::run_stage(s,std::move(writer))) {
            // Rebuild the target but keep the draws consumed by the failed attempt.
            const auto rng = serialize_rng_state();
            const int failures = a.isConnectedFails + 1;
            if (failures >= a.maxConnectedFails)
                throw std::runtime_error("Too many disconnected aggregates");
            Ball_group previous;
            previous.attrs = config;
            const auto prior = simulation_io::find_stage(folder,-1);
            if (prior.empty()) {
                previous.attrs.seed = a.seed;
                seed_generators(a.seed);
                simulation_initialization::initialize_configured(previous,folder,-1);
            } else {
                simulation_io::resume_stage(previous,prior,true);
            }
            restore_rng_state(rng);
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
        auto candidate = target.add_projectile(a.typeSim);
        if (candidate.attrs.num_particles <= a.num_particles)
            throw std::runtime_error("Growth stage did not add particles");
        candidate.attrs.simTimeElapsed = 0;
        if (simulation_io::run_stage(candidate,nullptr)) s = std::move(candidate);
        else if (++a.isConnectedFails >= a.maxConnectedFails)
            throw std::runtime_error("Too many disconnected aggregates");
    }
}
#endif

void run(const Ball_group& config, const std::string& location, StateCheck check)
{
    if (config.attrs.v2) {
#ifndef GPU_ENABLE
        try {
            Ball_group job;
            job.parse_input_file(location);
            run_v2(job, location, check);
        } catch (const std::exception& e) {
            MPIsafe_print(std::cerr,std::string("Stage failed: ")+e.what()+"\n");
            MPIsafe_exit(EXIT_FAILURE);
        } catch (...) {
            MPIsafe_print(std::cerr,"Stage failed while processing simulation data.\n");
            MPIsafe_exit(EXIT_FAILURE);
        }
#else
        MPIsafe_print(std::cerr,"v2 requires the CPU build.\n");
        MPIsafe_exit(EXIT_FAILURE);
#endif
    }
    else if (config.attrs.typeSim == collider)
    {
        #ifdef MPI_ENABLE
            MPI_Barrier(MPI_COMM_WORLD);
        #endif
        runCollider(config.attrs.output_folder, check);
    }
    else if (config.attrs.typeSim == BPCA || config.attrs.typeSim == BCCA || config.attrs.typeSim == BAPA)
    {
        if (config.attrs.N >=  0)
        {
            #ifdef MPI_ENABLE
                MPI_Barrier(MPI_COMM_WORLD);
            #endif
            runAggregation(config.attrs.output_folder, config.attrs.N, check);
        }
        else
        {
            MPIsafe_print(std::cerr,"ERROR: if simType is BPCA, N >= 0 must be true.\n");
        }
    }
    else if (config.attrs.typeSim == relax)
    {
        #ifdef MPI_ENABLE
            MPI_Barrier(MPI_COMM_WORLD);
        #endif
        runRelax(config.attrs.output_folder, check);
    }
    else if (config.attrs.typeSim == custom)
    {
        #ifdef MPI_ENABLE
            MPI_Barrier(MPI_COMM_WORLD);
        #endif
        runCustom(config.attrs.output_folder);
    }
    else
    {
        MPIsafe_print(std::cerr,"ERROR: input file needs to specify a simulation type (simType).\n");
    }

}
} // namespace simulation_workflow
