// DECCO simulation entry point. Original authors Job Guidos and Lucas Kolanz.
#include "ball_group.hpp"
#include "simulation_config.hpp"
#include "simulation_workflow.hpp"
#include "../timing/timing.hpp"
#include "../utilities/formatting.hpp"
#include <iostream>
#include <omp.h>

int main(int argc, char* argv[])
{
#ifdef MPI_ENABLE
    std::cerr << "MPI execution is disabled pending verification.\n";
    return EXIT_FAILURE;
#endif
#ifdef GPU_ENABLE
    std::cerr << "GPU enabled\n";
#endif
    if (argc > 2) {
        std::cerr << "Usage: Collider.x [input-directory]\n";
        return EXIT_FAILURE;
    }
    try {
        timey timer;
        timer.start_event("WholeThing");
        std::string location = argc == 2 ? argv[1] : "";
        if (!location.empty() && location.back() != '/') location += '/';

        Ball_group job;
        simulation_config::parse_input_file(job.attrs, location, true);
        const auto folder = job.attrs.output_folder;
        std::cerr << "Max possible threads on rank 0: " << omp_get_max_threads()
                  << "\nsimTimeSeconds: " << formatting::scientific(job.attrs.simTimeSeconds, 6)
                  << "\ntimeResolution: " << formatting::scientific(job.attrs.timeResolution, 6)
                  << "\nUsing " << (job.attrs.radiiDistribution == logNorm ? "logNormal" : "constant")
                  << " particle radii distribution\n";
        simulation_workflow::run(job, location);
        timer.end_event("WholeThing");
        timer.print_events();
        timer.save_events(folder + "timing.txt");
        return EXIT_SUCCESS;
    } catch (const std::exception& error) {
        std::cerr << "Simulation failed: " << error.what() << '\n';
    } catch (...) {
        std::cerr << "Simulation failed with an unknown error.\n";
    }
    return EXIT_FAILURE;
}
