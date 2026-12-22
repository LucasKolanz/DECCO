// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "simulation_runner.hpp"
#ifndef GPU_ENABLE
#include "ball_group.hpp"
#include "simulation_io.hpp"
#include "simulation_restart.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>
#include "contact_forces.hpp"
#include "../utilities/Utils.hpp"
#include "../utilities/MPI_utilities.hpp"
#include "../utilities/simple_graph.hpp"
#include <cstdio>
#include <ctime>
#include <iostream>
#include <sstream>
#include <vector>

void simulation_runner::step(Ball_group& state, int step, bool write_step)
{

    int world_rank = getRank();
    int world_size = getSize();
    /// FIRST PASS - Update Kinematic Parameters:
    // t.start_event("UpdateKinPar");

    state.half_step_updates();



    // t.end_event("UpdateKinPar");

    contact_forces::accumulate(state, write_step, world_rank, world_size);

    #ifdef MPI_ENABLE
        MPI_Allreduce(MPI_IN_PLACE,state.acc,state.attrs.num_particles*3,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE,state.aacc,state.attrs.num_particles*3,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
        double local_PE = state.PE;
        state.PE = 0.0;
        MPI_Reduce(&local_PE,&state.PE,1,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
    #endif

    if (state.attrs.weld)
    {
        state.group_accs_from_monomer(step,true);
    }

    // THIRD PASS - Calculate velocity for next step:
    state.full_step_updates(write_step,world_rank);

     // THIRD PASS END
    if (write_step && world_rank == 0)
    {
        state.attrs.num_writes ++;
    }

}

namespace {
using Counter = unsigned long long;

void progress(Ball_group& s, Counter current)
{
    auto& a = s.attrs;
    const auto now = time(nullptr);
    const double eta = (now-a.startProgress) * (double(a.steps-current)/a.skip) / 3600.;
    const double real = (now-a.start)/3600.;
    const double simulated = a.simTimeElapsed/3600.;
    std::fprintf(stderr,
        "%llu\t%2.0f%%\tETA: %5.2f\tReal: %5.2f\tSim: %5.2f hrs\tR/S: %5.2f\n",
        current, 100.*current/a.steps, eta, real, simulated, simulated > 0 ? real/simulated : 0.);
    a.startProgress = now;
}

void record_legacy(Ball_group& s, Counter current)
{
    if (s.attrs.world_rank != 0) return;
    simulation_io::record_energy(s);
    if (current / s.attrs.skip % 10 == 0) {
        std::cerr << "vMax = " << s.getVelMax() << "\nSteps recorded: " << current/s.attrs.skip
                  << "\nData Write to " << s.data->getFileName() << "\n";
        s.data->Write(s.ballBuffer,"simData",bufferlines);
        s.ballBuffer.assign(s.data->getWidth("simData")*bufferlines, 0.);
        s.data->Write(s.energyBuffer,"energy");
        s.energyBuffer.assign(s.data->getWidth("energy")*bufferlines, 0.);
        s.attrs.num_writes = 0;
    }
    s.attrs.lastWrite = time(nullptr);
}

enum class Output { legacy, v2 };

void record(Ball_group& s, Counter current, Output output, decco::io::Writer* writer)
{
    if (output == Output::v2) {
        const decco::io::Energy energy{s.PE, s.KE, s.PE+s.KE, s.mom.norm(), s.ang_mom.norm()};
        simulation_restart::save(s, current, writer, energy);
        s.attrs.num_writes = 0;
    } else {
        record_legacy(s, current);
    }
    s.KE = s.PE = 0;
    s.mom = s.ang_mom = vec3{};
}

Counter integrate(Ball_group& s, Counter first, Output output, decco::io::Writer* writer)
{
    auto& a = s.attrs;
    const bool v2 = output == Output::v2;
    a.world_rank = getRank();
    a.world_size = getSize();
    a.OMPthreads = s.get_num_threads();
    if (!a.world_rank) a.startProgress = time(nullptr);
    if (v2 && !a.mid_sim_restart) record(s, 0, output, writer);

    Counter current = first;
    for (; current < a.steps; ++current) {
        const bool interval = current % a.skip == 0;
        const bool save = interval || a.debug || (v2 && current == a.steps-1);
        const double dt = a.dt;
        // Legacy timestamps advance only at interval boundaries, even in debug mode.
        if (!v2 && interval) a.simTimeElapsed += dt * a.skip;

        const int diagnostic = static_cast<int>(
            std::min<Counter>(current, std::numeric_limits<int>::max()));
        if (a.JKR) s.sim_one_step_JKR(diagnostic, save);
        else simulation_runner::step(s, diagnostic, save);

        if (v2) a.simTimeElapsed += dt;
        if (interval && !a.world_rank) progress(s, current);
        if (save) record(s, current, output, writer);
    }
    return current;
}
} // namespace

void simulation_runner::run_v2(Ball_group& state, decco::io::Writer* writer)
{
    integrate(state, state.attrs.start_step, Output::v2, writer);
}

bool simulation_runner::run(Ball_group& state, unsigned long long start_step)
{
    if (!state.attrs.skip && start_step < state.attrs.steps)
        throw std::invalid_argument("Legacy recording interval must be positive");
    std::stringstream mess;
    mess << "==================" << '\n';
    mess << "NEW dt set to: " << state.attrs.dt << '\n';
    mess << "==================" << '\n';
    MPIsafe_print(std::cerr,mess.str());


    state.attrs.num_pairs = static_cast<int>(state.attrs.num_particles*(state.attrs.num_particles-1)/2);

    state.attrs.num_writes = 0;
    std::string message(
        "Beginning simulation...\nstart step:" +
        std::to_string(start_step)+'\n' +
        "Stepping through "+std::to_string(state.attrs.steps)+" steps.\n" +
        "Simulating "+dToSci(state.attrs.simTimeSeconds)+" seconds per sim.\n" +
        "Writing out every "+dToSci(state.attrs.timeResolution)+" seconds.\n" +
        "For a total of "+dToSci(state.attrs.simTimeSeconds/state.attrs.timeResolution)+" timesteps saved per sim.\n");
    MPIsafe_print(std::cerr,message);


    const auto next_step = integrate(state, start_step, Output::legacy, nullptr);

    //if this is an aggregation job, make sure the final state is all connected (we didnt miss the target)
    if (state.isAggregation())
    {
        // if (false)
        if (!isConnected(state.pos,state.R,state.attrs.num_particles))
        {
            state.attrs.isConnectedFails += 1;
            if (state.attrs.isConnectedFails < state.attrs.maxConnectedFails)
            {
                MPIsafe_print(std::cerr,"ERROR: aggregate failed isConnected "+std::to_string(state.attrs.isConnectedFails)+" times. Restarting sim. . .\n");
                // MPIsafe_exit(-1); //Want it to stop upon first aggregation fail?
            }
            else
            {
                MPIsafe_print(std::cerr,"ERROR: aggregate failed isConnected a max number of "+std::to_string(state.attrs.maxConnectedFails)+" times. Exiting sim. . .\n");
                MPIsafe_exit(-1);
            }
            return false;
        }
        else
        {
            MPIsafe_print(std::cerr,"Aggregate is connected.\n");
        }
    }

    if (state.attrs.world_rank == 0)
    {
        const time_t end = time(nullptr);

        std::cerr << "Simulation complete! \n"
                  << state.attrs.num_particles << " Particles and " << next_step << '/' << state.attrs.steps << " Steps.\n"
                  << "Simulated time: " << state.attrs.steps * state.attrs.dt << " seconds\n"
                  << "Computation time: " << end - state.attrs.start << " seconds\n";
        std::cerr << "\n===============================================================\n";
    }


    state.data->writeCheckpoint();
    state.attrs.isConnectedFails = 0;
    return true;
}
#endif
