// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "simulation_runner.hpp"
#ifndef GPU_ENABLE
#include "ball_group.hpp"
#include "simulation_io.hpp"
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

bool simulation_runner::run(Ball_group& state, unsigned long long start_step)
{

    bool write_step = false;

    std::stringstream mess;
    mess << "==================" << '\n';
    mess << "NEW dt set to: " << state.attrs.dt << '\n';
    mess << "==================" << '\n';
    MPIsafe_print(std::cerr,mess.str());


    state.attrs.world_rank = getRank();
    state.attrs.world_size = getSize();
    state.attrs.num_pairs = static_cast<int>(state.attrs.num_particles*(state.attrs.num_particles-1)/2);

    state.attrs.num_writes = 0;
    unsigned long long Step;
    // attrs.writeStep = false;

    if (state.attrs.world_rank == 0)
    {
        state.attrs.startProgress = time(nullptr);
    }

    std::string message(
        "Beginning simulation...\nstart step:" +
        std::to_string(start_step)+'\n' +
        "Stepping through "+std::to_string(state.attrs.steps)+" steps.\n" +
        "Simulating "+dToSci(state.attrs.simTimeSeconds)+" seconds per sim.\n" +
        "Writing out every "+dToSci(state.attrs.timeResolution)+" seconds.\n" +
        "For a total of "+dToSci(state.attrs.simTimeSeconds/state.attrs.timeResolution)+" timesteps saved per sim.\n");
    MPIsafe_print(std::cerr,message);


    state.attrs.OMPthreads = state.get_num_threads();


    for (Step = start_step; Step < state.attrs.steps; Step++)  // Steps start at 1 for non-restart because the 0 step is initial conditions.
    {
        // simTimeElapsed += dt; //New code #1
        // Check if this is a write step:
        if (Step % state.attrs.skip == 0) {
            // if (world_rank == 0)
            // {
            //     t.start_event("writeProgressReport");
            // }
            write_step = true;

            // #ifdef GPU_ENABLE
            //     #pragma acc update device(attrs.write_step)
            // #endif
            // std::cerr<<"Write step "<<Step<<std::endl;

            /////////////////////// Original code #1
            state.attrs.simTimeElapsed += state.attrs.dt * state.attrs.skip;
            ///////////////////////

            if (state.attrs.world_rank == 0)
            {
                // Progress reporting:
                float eta = ((time(nullptr) - state.attrs.startProgress) / static_cast<float>(state.attrs.skip) *
                             static_cast<float>(state.attrs.steps - Step)) /
                            3600.f;  // Hours.
                float real = (time(nullptr) - state.attrs.start) / 3600.f;
                float simmed = static_cast<float>(state.attrs.simTimeElapsed / 3600.f);
                float progress = (static_cast<float>(Step) / static_cast<float>(state.attrs.steps) * 100.f);
                fprintf(
                    stderr,
                    "%llu\t%2.0f%%\tETA: %5.2lf\tReal: %5.2f\tSim: %5.2f hrs\tR/S: %5.2f\n",
                    Step,
                    progress,
                    eta,
                    real,
                    simmed,
                    real / simmed);
                // fprintf(stdout, "%u\t%2.0f%%\tETA: %5.2lf\tReal: %5.2f\tSim: %5.2f hrs\tR/S: %5.2f\n", Step,
                // progress, eta, real, simmed, real / simmed);
                fflush(stdout);
                state.attrs.startProgress = time(nullptr);
                // t.end_event("writeProgressReport");
            }
        } else {
            write_step = state.attrs.debug;
        }


        // std::cerr<<"step: "<<Step<<"\tskip: "<<attrs.skip<<std::endl;

        // Physics integration step:
        if (state.attrs.JKR)
        {
            state.sim_one_step_JKR(Step,write_step);
        }
        else
        {
            simulation_runner::step(state,Step,write_step);
        }
        // #ifndef GPU_ENABLE
        // #else
        //     sim_one_step_GPU();
        // #endif

        if (write_step) {

            //test writing out the angular position
            // std::ofstream outfile;
            // outfile.open("/mnt/49f170a6-c9bd-4bab-8e52-05b43b248577/SpaceLab_branch/SpaceLab_data/jobs/JKRTest/angularPosition.txt", std::ios_base::app);

            // for (int i = 0; i < attrs.num_particles; ++i)
            // {
            //     outfile<<scientific(Eu0[i])<<','<<scientific(Eu[i])<<";";
            // }
            // outfile<<'\n';




            if (state.attrs.world_rank == 0)
            {
                simulation_io::record_energy(state);

                if (Step / state.attrs.skip % 10 == 0)
                {


                    std::cerr << "vMax = " << state.getVelMax() << "\nSteps recorded: " << Step / state.attrs.skip << '\n';
                    std::cerr << "Data Write to "<<state.data->getFileName()<<"\n";

                    std::cerr<<"bufferlines: "<<bufferlines<<std::endl;
                    state.data->Write(state.ballBuffer,"simData",bufferlines);

                    state.ballBuffer.clear();
                    state.ballBuffer = std::vector<double>(state.data->getWidth("simData")*bufferlines);
                    state.data->Write(state.energyBuffer,"energy");
                    state.energyBuffer.clear();
                    state.energyBuffer = std::vector<double>(state.data->getWidth("energy")*bufferlines);

                    state.attrs.num_writes = 0;

                }  // Data export end

                state.attrs.lastWrite = time(nullptr);
            }

            // Reinitialize energies for next step:
            state.KE = 0;
            state.PE = 0;
            #ifdef GPU_ENABLE
                #pragma acc update device(state.PE)
            #endif
            state.mom = {0, 0, 0};
            state.ang_mom = {0, 0, 0};

            // if (attrs.dynamicTime) { calibrate_dt(Step, false); }
            // t.end_event("writeStep");
        }  // writestep end
    }

    // #ifdef GPU_ENABLE
    //     #pragma acc exit data delete(accsq[0:attrs.num_particles*attrs.num_particles],\
    //         aaccsq[0:attrs.num_particles*attrs.num_particles],acc[0:attrs.num_particles],aacc[0:attrs.num_particles])
    //     #pragma acc exit data delete(m[0:attrs.num_particles],w[0:attrs.num_particles],vel[0:attrs.num_particles],\
    //         pos[0:attrs.num_particles],R[0:attrs.num_particles],distances[0:attrs.num_pairs])
    //     #pragma acc exit data delete(attrs.dt,attrs.num_pairs,attrs.num_particles,attrs.Ha,\
    //         attrs.kin,attrs.kout,attrs.h_min,attrs.u_s,attrs.u_r,attrs.world_rank,attrs.world_size,attrs.write_step,PE)
    //     // #pragma acc exit data delete(this)
    // #endif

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
                  << state.attrs.num_particles << " Particles and " << Step << '/' << state.attrs.steps << " Steps.\n"
                  << "Simulated time: " << state.attrs.steps * state.attrs.dt << " seconds\n"
                  << "Computation time: " << end - state.attrs.start << " seconds\n";
        std::cerr << "\n===============================================================\n";
    }


    state.data->writeCheckpoint();
    state.attrs.isConnectedFails = 0;
    return true;
}
#endif
