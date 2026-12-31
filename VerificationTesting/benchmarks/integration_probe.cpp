// This TU replaces simulation_runner.o in the benchmark build only.
// Including the runner gives both revisions the exact internal integration loop.
#include "simulation_runner.cpp"
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <omp.h>
#include <string>

namespace {
void initialize(Ball_group& b, bool jkr, bool welded, materials material, int threads)
{
    auto& a = b.attrs;
    a.typeSim = collider;
    a.weld = welded;
    a.OMPthreads = threads;
    a.dt = jkr ? 1e-15 : 1e-13;
    a.v2 = a.debug = false;
    a.simTimeElapsed = a.G = 0;
#ifdef DECCO_REFERENCE
    a.JKR = jkr;
    a.material = material;
    a.kin = 100;
    a.kout = 16;
    a.u_s = 0.1;
    a.u_r = 1e-5;
    a.Ha = 4.7e-12;
    a.h_min = 1e-7;
#else
    a.interactions.wada.material = material;
    auto& p = a.interactions.linear;
    p.loading_stiffness = 100;
    p.unloading_stiffness = 16;
    p.sliding_friction = 0.1;
    p.rolling_friction = 1e-5;
    a.interactions.vdw.hamaker_constant = 4.7e-12;
    a.interactions.vdw.min_effective_separation = 1e-7;
#endif
    // Two facing sheets, one contact per particle. Weld each sheet as one body.
    const int n = a.num_particles;
    const int side = static_cast<int>(std::ceil(std::sqrt(n/2.0)));
    for (int i = 0; i < n; ++i) {
        const int slot = i / 2;
        const double sign = i % 2 ? 1.0 : -1.0;
        b.R[i] = 1e-5;
        b.m[i] = 9.42477796076938e-15;
        b.group[i] = welded ? i % 2 : 0;
        b.pos[i] = {sign * (1e-5 - 5e-10), 2.5e-5*(slot % side), 2.5e-5*(slot / side)};
        b.vel[i] = {-sign * 0.2, sign * 0.03, sign * 0.01};
        b.w[i] = b.acc[i] = b.aacc[i] = b.velh[i] = b.wh[i] = {0,0,0};
    }
    if (jkr) {
        b.JKRpropertiesInit(material);
        b.setMass();
        b.JKRreducedInit();
    }
    for (int i = 0; i < n; ++i) b.moi[i] = 0.4*b.m[i]*b.R[i]*b.R[i];
    if (welded) b.allocate_weld_group(2);
    std::fill_n(b.distances, a.num_pairs, 0.0);
    b.KE = b.PE = 0;
    b.mom = b.ang_mom = {0,0,0};
    if (jkr) b.init_conditions_JKR();
    else b.init_conditions();
}

template<class Loop>
double measure(Ball_group& b, int steps, Loop loop)
{
    // Exclude allocation, initialization, warm-up and output. No save intervals.
    constexpr int warmup = 4;
    b.attrs.skip = steps + warmup + 2;
    b.attrs.steps = warmup + 1;
    const auto first = loop(1);
    b.attrs.steps = first + steps;
    const auto start = std::chrono::steady_clock::now();
    const auto end = loop(first);
    const auto finish = std::chrono::steady_clock::now();
    if (first != warmup + 1 || end != first + steps)
        throw std::runtime_error("Incomplete integration");
    return std::chrono::duration<double>(finish - start).count();
}
}

int main(int argc, char** argv)
{
    if (argc != 6) return 2;
    const std::string model = argv[1];
    const int n = std::stoi(argv[2]), steps = std::stoi(argv[3]), threads = std::stoi(argv[4]);
    const bool jkr = model == "quartz" || model == "carbon";
    const bool welded = model == "welded_vdw" || model == "welded_none";
    const bool dry = model == "linear_none" || model == "welded_none";
    omp_set_dynamic(0);
    int actual = 0;
    #pragma omp parallel num_threads(threads)
    {
        #pragma omp single
        actual = omp_get_num_threads();
    }
    if (actual != threads || (jkr && threads != 1)) return 3;
#ifdef DECCO_REFERENCE
    if (dry) return 4;
    Ball_group b(n, jkr);
#else
    Ball_group b(n, jkr ? interactions::wada :
                 (dry ? interactions::linear_none : interactions::linear_vdw));
#endif
    initialize(b, jkr, welded, model == "carbon" ? amorphousCarbon : quartz, threads);
#ifdef DECCO_REFERENCE
    const double elapsed = measure(b, steps, [&](Counter first) {
        return integrate(b, first, Output::legacy, nullptr);
    });
#else
    const double elapsed = interactions::dispatch(b.attrs.interactions.models, [&](auto physics) {
        using P = decltype(physics);
        return measure(b, steps, [&](Counter first) {
            return integrate_impl<P::contact, P::attraction>(b, first, Output::legacy, nullptr);
        });
    });
#endif
    std::ofstream out(argv[5]);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << std::setprecision(17) << elapsed << '\n';
    for (int i = 0; i < n; ++i) {
        for (const auto& v : {b.pos[i], b.vel[i], b.w[i]})
            for (int k = 0; k < 3; ++k) out << v[k] << ' ';
        out << '\n';
    }
    out.close();
}
