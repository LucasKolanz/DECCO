#include "stage_io.hpp"
#include "ball_group.hpp"
#include "simulation_runner.hpp"
#include "simulation_restart.hpp"
#include "../utilities/Utils.hpp"
#include "../utilities/simple_graph.hpp"
#include "../data/data_io.hpp"
#include <algorithm>
#include <limits>
#include <fstream>
#include <regex>
#include <stdexcept>

namespace stage_io {
using namespace decco::io;
std::string prefix(const std::string& path)
{
    auto suffix = fs::path(path).extension() == ".csv" ? "trajectory.csv" : "data.h5";
    return path.substr(0, path.size()-std::string(suffix).size());
}

namespace {
Layout stage_layout(const Ball_group& state)
{
    const auto& a = state.attrs;
    return {a.data_type == 1 ? Format::csv : Format::hdf5, Schema::v2,
            static_cast<std::size_t>(a.num_particles)};
}
}

bool is_v2(const std::string& path)
{
    return detect_schema(path) == Schema::v2;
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
    auto reader = open_trajectory(path);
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

} // namespace

std::string output(const Ball_group& state)
{
    const auto& a = state.attrs;
    const auto name = trajectory_name(stage_layout(state), a.typeSim == relax);
    return (fs::path(a.output_folder)/name).string();
}

bool run_stage(Ball_group& s, std::unique_ptr<Writer> writer)
{
    auto& a = s.attrs;
    const auto path = output(s);
    const auto base = prefix(path);
    if (!a.steps || !a.skip || a.skip == std::numeric_limits<Step>::max() ||
        !(a.dt > 0) || !std::isfinite(a.dt))
        throw std::runtime_error("Invalid integration schedule");
    if (!a.mid_sim_restart) {
        a.start_step = 1;
        on_root([&] {
            if (fs::exists(base+"checkpoint.txt") || fs::exists(base+"restart.csv"))
                throw std::runtime_error("Stage already exists: " + base);
            writer = create_trajectory(path, stage_layout(s));
        });
    }
    simulation_runner::run_v2(s, writer.get());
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
#endif
} // namespace stage_io
