/**
 * @file simulation_runner.cpp
 * @brief Advance CPU trajectories and coordinate saving and completion.
 * @ingroup decco_integration
 * @see @ref decco_integration_guide
 * @see @ref decco_execution_guide
 */
// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "interactions/interaction_dispatch.hpp"
#include "simulation_runner.hpp"
#ifndef GPU_ENABLE
#include "ball_group.hpp"
#include "simulation_io.hpp"
#include "simulation_restart.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include "interactions/pair_interactions.hpp"
#include "../utilities/formatting.hpp"
#include "../utilities/MPI_utilities.hpp"
#include "../utilities/connectivity.hpp"
#include <cstdio>
#include <ctime>
#include <iostream>
#include <sstream>
#include <vector>

template<AttractionModel Attraction>
static void linear_step(Ball_group& state, int step, bool write_step)
{

    int world_rank = getRank();
    int world_size = getSize();
    /// FIRST PASS - Update Kinematic Parameters:
    // t.start_event("UpdateKinPar");

    state.half_step_updates();



    // t.end_event("UpdateKinPar");

    pair_interactions::accumulate<ContactModel::LinearHysteretic, false, Attraction>(
        state, world_rank, world_size, step, write_step);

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

void simulation_runner::step(Ball_group& state, int step, bool write_step)
{
    if (state.attrs.interactions.models.dry_linear())
        linear_step<AttractionModel::None>(state, step, write_step);
    else
        linear_step<AttractionModel::VanDerWaals>(state, step, write_step);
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

using simulation_io::Output;

template<ContactModel Model, AttractionModel Attraction>
Counter integrate_impl(Ball_group& s, Counter first, Output output, decco::io::Writer* writer)
{
    auto& a = s.attrs;
    const bool v2 = output == Output::v2;
    simulation_restart::FrameBuffer buffer(writer);
    a.world_rank = getRank();
    a.world_size = getSize();
    if (!a.world_rank) a.startProgress = time(nullptr);
    if (v2 && !a.mid_sim_restart) simulation_io::record_frame(s, 0, output, buffer);

    Counter current = first;
    for (; current < a.steps; ++current) {
        const bool interval = current % a.skip == 0;
        const bool save = interval || a.debug || (v2 && current == a.steps-1);
        const double dt = a.dt;
        // Legacy timestamps advance only at interval boundaries, even in debug mode.
        if (!v2 && interval) a.simTimeElapsed += dt * a.skip;

        const int diagnostic = static_cast<int>(
            std::min<Counter>(current, std::numeric_limits<int>::max()));
        if constexpr (Model == ContactModel::Wada) s.sim_one_step_JKR(diagnostic, save);
        else linear_step<Attraction>(s, diagnostic, save);

        if (v2) a.simTimeElapsed += dt;
        if (interval && !a.world_rank) progress(s, current);
        if (save) simulation_io::record_frame(s, current, output, buffer);
    }
    return current;
}

} // namespace

void simulation_runner::run_v2(Ball_group& state, decco::io::Writer* writer)
{
    interactions::dispatch(state.attrs.interactions.models, [&](auto physics) {
        run_v2(physics, state, writer);
    });
}

template<class Physics>
void simulation_runner::run_v2(Physics, Ball_group& state, decco::io::Writer* writer)
{
    integrate_impl<Physics::contact, Physics::attraction>(state, state.attrs.start_step, Output::v2, writer);
}

bool simulation_runner::run(Ball_group& state, unsigned long long start_step)
{
    return interactions::dispatch(state.attrs.interactions.models, [&](auto physics) {
        return run(physics, state, start_step);
    });
}

template<class Physics>
bool simulation_runner::run(Physics, Ball_group& state, unsigned long long start_step)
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
        "Simulating "+formatting::scientific(state.attrs.simTimeSeconds, 6)+" seconds per sim.\n" +
        "Writing out every "+formatting::scientific(state.attrs.timeResolution, 6)+" seconds.\n" +
        "For a total of "+formatting::scientific(state.attrs.simTimeSeconds/state.attrs.timeResolution, 6)+" timesteps saved per sim.\n");
    MPIsafe_print(std::cerr,message);


    const auto next_step = integrate_impl<Physics::contact, Physics::attraction>(
        state, start_step, Output::legacy, nullptr);

    //if this is an aggregation job, make sure the final state is all connected (we didnt miss the target)
    if (state.isAggregation())
    {
        // if (false)
        if (!connectivity::is_connected(state.pos,state.R,state.attrs.num_particles))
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

template bool simulation_runner::run(interactions::LinearVdw, Ball_group&, unsigned long long);
template bool simulation_runner::run(interactions::LinearNone, Ball_group&, unsigned long long);
template bool simulation_runner::run(interactions::Wada, Ball_group&, unsigned long long);
template void simulation_runner::run_v2(interactions::LinearVdw, Ball_group&, decco::io::Writer*);
template void simulation_runner::run_v2(interactions::LinearNone, Ball_group&, decco::io::Writer*);
template void simulation_runner::run_v2(interactions::Wada, Ball_group&, decco::io::Writer*);
#endif
