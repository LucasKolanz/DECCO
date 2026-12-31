// Short, deterministic integration runs for verify_interactions.py.
// Exercise the production stage runner without changing Collider's MPI guard.
#include "../Collider/ball_group.hpp"
#include "../Collider/interactions/interaction_initialization.hpp"
#include "../Collider/interactions/interaction_validation.hpp"
#include "../utilities/MPI_utilities.hpp"
#include "../Collider/interactions/interaction_dispatch.hpp"
#include "../Collider/interactions/pair_interactions.hpp"
#include <algorithm>
#include <vector>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef GPU_ENABLE
#include <openacc.h>
#endif

namespace {
void require(bool ok, const char* detail)
{
    if (!ok) throw std::runtime_error(detail);
}

void check_support()
{
    using namespace interactions;
    for (auto m : {linear_vdw, linear_none, wada,
                   InteractionModels{ContactModel::Wada, AttractionModel::VanDerWaals}}) {
        for (auto backend : {Backend::Cpu, Backend::Gpu}) {
            for (bool welded : {false, true}) {
                const bool vdw = m.attraction_model == AttractionModel::VanDerWaals;
                const bool expected = backend == Backend::Gpu
                    ? !m.uses_wada() && vdw && !welded
                    : !m.uses_wada() || (!vdw && !welded);
                bool accepted = true;
                try { validate_execution(m, welded, backend); }
                catch (const std::invalid_argument&) { accepted = false; }
                require(accepted == expected, "Incorrect model/backend capability");
            }
        }
    }
}

#ifndef GPU_ENABLE
// Emulate rank ownership without a launcher. Distinct copies ensure that
// one rank cannot repair missing history updates on another rank.
void check_partitions(const Ball_group& initial)
{
    const int n = initial.attrs.num_particles;
    auto evaluate = [n](Ball_group& b, int rank, int size) {
        b.PE = 0;
        for (int i = 0; i < n; ++i) b.acc[i] = b.aacc[i] = {0,0,0};
        std::fill_n(b.distances, b.attrs.num_pairs, 99.0);
        interactions::dispatch(b.attrs.interactions.models, [&](auto physics) {
            using P = decltype(physics);
            pair_interactions::accumulate<P::contact, false, P::attraction>(b, rank, size, 1, true);
        });
    };
    Ball_group full(initial);
    evaluate(full, 0, 1);
    for (int size : {2, 3, 17}) {
        std::vector<vec3> acc(n, vec3{}), spin(n, vec3{});
        double energy = 0;
        double force_scale = 0, spin_scale = 0;
        for (int rank = 0; rank < size; ++rank) {
            Ball_group part(initial);
            evaluate(part, rank, size);
            for (int i = 0; i < n; ++i) {
                acc[i] += part.acc[i];
                spin[i] += part.aacc[i];
                force_scale += part.acc[i].norm();
                spin_scale += part.aacc[i].norm();
                for (int j = 0; j < i; ++j) {
                    const int e = i*(i-1)/2 + j;
                    const bool internal = part.attrs.weld && part.group[i] == part.group[j];
                    const double expected = !internal && e % size == rank
                        ? (part.pos[i] - part.pos[j]).norm() : 99.0;
                    require(part.distances[e] == expected, "Incorrect pair ownership");
                }
            }
            energy += part.PE;
        }
        require(std::abs(full.PE - energy) <= 1e-11 * std::abs(full.PE), "Partition energy mismatch");
        for (int i = 0; i < n; ++i) {
            require((acc[i] - full.acc[i]).norm() <= 1e-11 * force_scale, "Partition force mismatch");
            require((spin[i] - full.aacc[i]).norm() <= 1e-11 * spin_scale, "Partition torque mismatch");
        }
    }
}
#endif

void simulate(const std::string& root, int threads, const std::string& name,
              InteractionModels models, bool welded, materials material = quartz)
{
    constexpr int n = 6;
    Ball_group b(n, models);
    auto& a = b.attrs;
    const bool jkr = models.uses_wada();
    a.interactions.wada.material = material;
    a.weld = welded;
    interactions::validate_execution(models, welded);
    a.output_folder = root + "/" + name + "-" + std::to_string(getRank()) + "/";
    fs::create_directories(a.output_folder);
    a.typeSim = collider;
    a.data_type = 1;
    a.v2 = a.debug = false;
    a.OMPthreads = threads;
    a.dt = jkr ? 1e-13 : 0.001;
    a.steps = 9;
    a.skip = 2;
    a.simTimeElapsed = 0;
    a.simTimeSeconds = a.steps * a.dt;
    a.timeResolution = a.skip * a.dt;
    a.G = 0;
    a.interactions.linear.loading_stiffness = 8;
    a.interactions.linear.unloading_stiffness = 4;
    a.interactions.linear.sliding_friction = 0.1;
    a.interactions.linear.rolling_friction = 1e-5;
    // Keep a nonzero Hamaker constant even for dry runs to expose wrong dispatch.
    a.interactions.vdw.hamaker_constant = 0.025;
    a.interactions.vdw.min_effective_separation = 0.2;
    const double spacing = jkr ? 2e-5 - 1e-9 : 1.85;
    for (int i = 0; i < n; ++i) {
        b.R[i] = jkr ? 1e-5 : 1;
        b.m[i] = 1;
        b.group[i] = welded ? i / 2 : i;
        b.pos[i] = {i * spacing, 0, 0};
        b.vel[i] = {0.1 * (2 - i), 0.03 * (i % 3), 0.01};
        b.w[i] = {0, 0.01, 0.02 * i};
        b.velh[i] = b.wh[i] = {0,0,0};
    }
    if (jkr) {
        b.JKRpropertiesInit(material);
        b.setMass();
        b.JKRreducedInit();
    }
    for (int i = 0; i < n; ++i) b.moi[i] = 0.4 * b.m[i] * b.R[i] * b.R[i];
    if (welded) b.allocate_weld_group(n / 2);
    b.PE = b.KE = 0;
    b.mom = b.ang_mom = {0,0,0};
    std::fill_n(b.distances, a.num_pairs, 0.0);
    interactions::initialize_forces(b);
    b.PE = b.KE = 0;
    b.mom = b.ang_mom = {0,0,0};
#ifndef GPU_ENABLE
    check_partitions(b);
#endif
    b.init_data(0);
    const int width = b.data->getWidth("energy");
    require(width == 6, "Unexpected energy layout");
    b.buffers.particles.resize(bufferlines * b.data->getWidth("simData"));
    b.buffers.energy.resize(bufferlines * width);
    require(b.sim_looper(1), "Integration rejected");
#ifdef MPI_ENABLE
    // All ranks must finish with the same integrated state. Pair history
    // stays rank-local and energy is reduced only to rank zero.
    for (auto field : {b.pos, b.vel, b.w}) {
        double expected[n * 3];
        for (int i = 0; i < n; ++i)
            for (int k = 0; k < 3; ++k) expected[3*i+k] = field[i][k];
        MPI_Bcast(expected, n * 3, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        for (int i = 0; i < n; ++i)
            for (int k = 0; k < 3; ++k)
                require(field[i][k] == expected[3*i+k], "Divergent final state across ranks");
    }
#endif
    if (getRank() == 0) {
        require(a.num_writes == 4, "Missing recorded frames");
        std::ofstream out(root + "/" + name + ".txt");
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out << std::setprecision(17);
        for (int frame = 0; frame < 4; ++frame) {
            for (int k = 0; k < width; ++k) out << b.buffers.energy[frame * width + k] << ' ';
            out << '\n';
        }
        for (int i = 0; i < n; ++i) {
            for (const auto& v : {b.pos[i], b.vel[i], b.w[i]})
                for (int k = 0; k < 3; ++k) out << v[k] << ' ';
            out << '\n';
        }
        out.close();
    }
    b.freeMemory();
}
}

int main(int argc, char** argv)
{
#ifdef MPI_ENABLE
    int provided = 0;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
#endif
    try {
        require(argc == 5, "Expected directory, threads, ranks and backend");
#if defined(GPU_ENABLE)
        const char* backend = "gpu";
#elif defined(MPI_ENABLE)
        const char* backend = "mpi";
#elif defined(_OPENMP)
        const char* backend = "omp";
#else
        const char* backend = "serial";
#endif
        require(std::string(argv[4]) == backend, "Unexpected backend build");
        const int threads = std::stoi(argv[2]);
        require(getSize() == std::stoi(argv[3]), "Unexpected MPI world size");
#ifdef MPI_ENABLE
        require(provided >= MPI_THREAD_FUNNELED, "MPI lacks funneled thread support");
#endif
#ifdef _OPENMP
        omp_set_dynamic(0);
        int actual = 0;
        #pragma omp parallel num_threads(threads)
        {
            #pragma omp single
            actual = omp_get_num_threads();
        }
        require(actual == threads, "OpenMP team size differs from request");
#else
        require(threads == 1, "OpenMP was not compiled in");
#endif
#ifdef GPU_ENABLE
        int device = 0;
        #pragma acc parallel copyout(device) num_gangs(1) num_workers(1) vector_length(1)
        { device = acc_on_device(acc_device_nvidia); }
        require(device, "OpenACC did not execute on an NVIDIA device");
#endif
        check_support();
        simulate(argv[1], threads, "linear_vdw", interactions::linear_vdw, false);
#ifndef GPU_ENABLE
        simulate(argv[1], threads, "linear_none", interactions::linear_none, false);
        simulate(argv[1], threads, "welded_vdw", interactions::linear_vdw, true);
        simulate(argv[1], threads, "welded_none", interactions::linear_none, true);
        simulate(argv[1], threads, "quartz", interactions::wada, false, quartz);
        simulate(argv[1], threads, "carbon", interactions::wada, false, amorphousCarbon);
#endif
    } catch (const std::exception& e) {
        std::cerr << "Interaction probe failed: " << e.what() << '\n';
#ifdef MPI_ENABLE
        MPI_Abort(MPI_COMM_WORLD, 1);
#endif
        return 1;
    }
#ifdef MPI_ENABLE
    MPI_Finalize();
#endif
}
