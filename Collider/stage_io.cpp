#include "stage_io.hpp"
#include "ball_group.hpp"
#include "simulation_initialization.hpp"
#include "simulation_runner.hpp"
#include "simulation_restart.hpp"
#include "../utilities/Utils.hpp"
#include "../utilities/simple_graph.hpp"
#include "../data/legacy_io.hpp"
#include "../data/v2_csv.hpp"
#ifdef HDF5_ENABLE
#include "../data/v2_hdf5.hpp"
#include <H5Cpp.h>
#endif
#include <algorithm>
#include <limits>
#include <fstream>
#include <regex>
#include <stdexcept>

namespace stage_io {
using namespace decco::io;
namespace {
std::string prefix(const std::string& path)
{
    auto suffix = fs::path(path).extension() == ".csv" ? "trajectory.csv" : "data.h5";
    return path.substr(0, path.size()-std::string(suffix).size());
}

std::unique_ptr<Reader> open_snapshot(const std::string& path)
{
    if (!is_v2(path)) return open_legacy(path);
    if (fs::path(path).extension() == ".csv") return open_v2_csv(path);
#ifdef HDF5_ENABLE
    return open_v2_hdf5(path);
#else
    throw std::runtime_error("HDF5 input requires HDF5_TEST=1");
#endif
}
}

bool is_v2(const std::string& path)
{
    if (fs::path(path).extension() == ".csv")
        return path.size() >= 14 && path.compare(path.size()-14,14,"trajectory.csv") == 0;
#ifdef HDF5_ENABLE
    if (fs::path(path).extension() != ".h5") return false;
    H5::H5File file(path, H5F_ACC_RDONLY);
    return H5Lexists(file.getId(), "schema_version", H5P_DEFAULT) > 0;
#else
    return false;
#endif
}

std::string find(const std::string& folder, int index, bool relaxation)
{
    static const std::regex pattern(R"(^(\d+)_(RELAX)?(trajectory\.csv|simData\.csv|data\.h5)$)");
    int best = -1;
    std::string result;
    bool ambiguous = false;
    for (const auto& entry : fs::directory_iterator(folder)) {
        const auto name = entry.path().filename().string();
        std::smatch match;
        if (!std::regex_match(name, match, pattern) || match[2].matched != relaxation) continue;
        const int n = std::stoi(match[1].str());
        if ((index >= 0 && n != index) || n < best) continue;
        ambiguous = n == best;
        best = n;
        result = entry.path().string();
    }
    if (ambiguous) throw std::runtime_error("Multiple trajectories for stage " + std::to_string(best));
    return result;
}

void load_snapshot(Ball_group& state, const std::string& path)
{
    auto reader = open_snapshot(path);
    const auto constants = reader->read_constants();
    const auto frame = reader->read_last_frame();
    const int n = static_cast<int>(constants.size());
    state.allocate_group(n);
    int groups = 1;
    for (int i = 0; i < n; ++i) {
        const auto& c = constants[i];
        const auto& p = frame.particles[i];
        state.R[i] = c.radius;
        state.m[i] = c.mass;
        state.moi[i] = c.moment_of_inertia;
        state.group[i] = p.group_id;
        if (state.attrs.weld && (p.group_id < 0 || p.group_id >= n))
            throw std::runtime_error("Invalid welded group index");
        if (p.group_id >= 0 && p.group_id < n) groups = std::max(groups,p.group_id+1);
        auto vector = [](const Vector3& v) { return vec3(v[0],v[1],v[2]); };
        state.pos[i] = vector(p.position);
        state.vel[i] = vector(p.velocity);
        state.w[i] = vector(p.angular_velocity);
    }
    state.attrs.num_groups = groups;
    state.attrs.num_particles_added = n;
    state.attrs.start_index = n;
    if (state.attrs.JKR) {
        state.allocate_group_JKR(n);
        state.JKRpropertiesInit(state.attrs.material);
        state.JKRreducedInit();
    }
    if (state.attrs.weld) state.allocate_weld_group(groups);
    state.calc_helpfuls();
}

#ifndef GPU_ENABLE
namespace {
template<class Action> void on_root(Action action)
{
    std::string message;
    if (!getRank()) {
        try { action(); }
        catch (const std::exception& ex) { message = ex.what(); }
        catch (...) { message = "Stage I/O failed"; }
    }
    MPIsafe_bcast_string(message,0);
    if (!message.empty()) throw std::runtime_error(message);
}

std::string output(const Ball_group& state)
{
    const auto& a = state.attrs;
    const auto name = std::to_string(a.num_particles) + "_" +
        (a.typeSim == relax ? "RELAX" : "") +
        (a.data_type == 1 ? "trajectory.csv" : "data.h5");
    return (fs::path(a.output_folder)/name).string();
}

void record(Ball_group& s, Writer* writer, Step step)
{
    Energy energy{s.PE, s.KE, s.PE+s.KE, s.mom.norm(), s.ang_mom.norm()};
    simulation_restart::save(s, step, writer, energy);
    s.KE = s.PE = 0;
    s.mom = s.ang_mom = vec3{};
    s.attrs.num_writes = 0;
}

bool integrate(Ball_group& s, std::unique_ptr<Writer> writer)
{
    auto& a = s.attrs;
    const auto path = output(s);
    const auto base = prefix(path);
    if (!a.steps || !a.skip || a.skip == std::numeric_limits<Step>::max() ||
        !(a.dt > 0) || !std::isfinite(a.dt))
        throw std::runtime_error("Invalid integration schedule");
    a.world_rank = getRank();
    a.world_size = getSize();
    a.OMPthreads = s.get_num_threads();
    if (!a.mid_sim_restart) {
        a.start_step = 1;
        on_root([&] {
            if (fs::exists(base+"checkpoint.txt") || fs::exists(base+"restart.csv"))
                throw std::runtime_error("Stage already exists: " + base);
            if (a.data_type == 1) writer = create_v2_csv(path,a.num_particles);
#ifdef HDF5_ENABLE
            else writer = create_v2_hdf5(path,a.num_particles);
#else
            else throw std::runtime_error("HDF5 output requires HDF5_TEST=1");
#endif
        });
        record(s, writer.get(), 0);
    }
    for (Step step = a.start_step; step < a.steps; ++step) {
        const bool save = a.debug || step % a.skip == 0 || step == a.steps-1;
        const double dt = a.dt;
        // The existing force kernels use the integer argument for diagnostics.
        const int diagnostic = int(std::min<Step>(step, std::numeric_limits<int>::max()));
        if (a.JKR) s.sim_one_step_JKR(diagnostic,save);
        else simulation_runner::step(s,diagnostic,save);
        a.simTimeElapsed += dt;
        if (save) record(s,writer.get(),step);
    }
    writer.reset();
    a.mid_sim_restart = false;
    if (s.isAggregation() && !isConnected(s.pos,s.R,a.num_particles)) {
        // Keep rejected results outside discovery and make the stage name reusable.
        on_root([&] {
            int attempt = 1;
            std::string dest;
            do { dest = base+"rejected_"+std::to_string(attempt++); } while (fs::exists(dest));
            fs::create_directory(dest);
            auto move = [&](const std::string& src) {
                fs::rename(src,fs::path(dest)/fs::path(src).filename());
            };
            move(path);
            if (a.data_type == 1) { move(base+"particles.csv"); move(base+"energy.csv"); }
            move(base+"restart.csv");
        });
        return false;
    }
    on_root([&] {
        std::ofstream marker;
        marker.exceptions(std::ios::badbit | std::ios::failbit);
        marker.open(base+"checkpoint.txt");
        marker.close();
    });
    a.isConnectedFails = 0;
    return true;
}
} // namespace

void run(Ball_group& s, const std::string& input, void (*check)(Ball_group&))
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
    const auto path = find(folder, relaxing ? a.relax_index : -1, relaxing);
    if (path.empty()) {
        a.seed = set_seed_from_input(input,folder+"seedFile.txt");
        simulation_initialization::initialize_configured(s,folder,-1);
        if (check && a.typeSim != custom) check(s);
        if (!growth || a.num_particles == a.N) {
            integrate(s,nullptr);
            return;
        }
    } else {
        if (!is_v2(path))
            throw std::runtime_error("Use a fresh v2 output folder or resume this job in legacy mode");
        if ((fs::path(path).extension() == ".csv") != (a.data_type == 1))
            throw std::runtime_error("Cannot switch formats during restart");
        const bool done = fs::exists(prefix(path)+"checkpoint.txt");
        const auto n = std::stoi(fs::path(path).filename().string());
        if (done && (!growth || n >= a.N)) return;
        const auto config = a;
        auto writer = simulation_restart::resume(s,path,done);
        if (a.num_particles != n || output(s) != path)
            throw std::runtime_error("Restart does not match stage name");
        if (!done && !integrate(s,std::move(writer))) {
            // Rebuild the target but keep the draws consumed by the failed attempt.
            const auto rng = serialize_rng_state();
            const int failures = a.isConnectedFails + 1;
            if (failures >= a.maxConnectedFails)
                throw std::runtime_error("Too many disconnected aggregates");
            Ball_group previous;
            previous.attrs = config;
            const auto prior = find(folder,-1);
            if (prior.empty()) {
                previous.attrs.seed = a.seed;
                seed_generators(a.seed);
                simulation_initialization::initialize_configured(previous,folder,-1);
            } else {
                simulation_restart::resume(previous,prior,true);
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
        if (integrate(candidate,nullptr)) s = std::move(candidate);
        else if (++a.isConnectedFails >= a.maxConnectedFails)
            throw std::runtime_error("Too many disconnected aggregates");
    }
}
#endif
} // namespace stage_io
