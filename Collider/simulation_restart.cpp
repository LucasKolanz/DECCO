/**
 * @file simulation_restart.cpp
 * @brief Publish and restore collective CPU checkpoints.
 * @ingroup decco_stage_io
 * @see @ref decco_execution_guide
 */
#include "simulation_restart.hpp"
#include "../utilities/rotation.hpp"
#include "../utilities/matrix3.hpp"
#include "ball_group.hpp"
#include "interactions/interaction_restart.hpp"
#include "interactions/interaction_validation.hpp"
#include "interactions/interaction_initialization.hpp"
#include "../utilities/MPI_utilities.hpp"
#include <iostream>
#include "../utilities/random_engine.hpp"
#include "../data/resume.hpp"
#include <algorithm>
#include <charconv>
#include <cstring>
#include <fstream>
#include <limits>
#include <type_traits>
#include <string_view>

namespace simulation_restart {
namespace {
void require(bool ok, const std::string& message)
{
    if (!ok) throw std::runtime_error(message);
}

struct Files {
    std::string base;
    bool csv;
    explicit Files(const std::string& path, bool completed = false)
    {
        csv = fs::path(path).extension() == ".csv";
        const std::string suffix = csv ? "trajectory.csv" :
            (fs::path(path).extension() == ".hdf5" ? "data.hdf5" : "data.h5");
        require(path.size() > suffix.size() &&
                path.compare(path.size()-suffix.size(), suffix.size(), suffix) == 0,
                "Expected a prefixed trajectory.csv or data.h5 path");
        base = path.substr(0, path.size()-suffix.size());
        require(fs::exists(base+"checkpoint.txt") == completed, "Stage completion marker mismatch");
    }
    std::string restart() const { return base+"restart.csv"; }
};

// Stream tagged CSV records. Binary64 bit patterns preserve signed zero,
// infinite timestep sentinels and the NaNs marking inactive JKR contacts.
struct Archive {
    std::istream* in;
    std::ostream* out;
    Step hash = 14695981039346656037ULL;
    std::string line;
    std::size_t cursor = 0;
    std::uintmax_t bytes = 0;

    void digest()
    {
        for (unsigned char c : line) hash = (hash ^ c)*1099511628211ULL;
        hash = (hash ^ 10)*1099511628211ULL;
    }

    template<class T> void field(T& value)
    {
        if constexpr (std::is_same_v<T, double>) {
            static_assert(sizeof(double) == sizeof(Step));
            Step bits;
            if (!in) std::memcpy(&bits, &value, sizeof bits);
            field(bits);
            if (in) std::memcpy(&value, &bits, sizeof bits);
        } else if constexpr (std::is_same_v<T, bool>) {
            int x = value;
            field(x);
            require(x == 0 || x == 1, "Bad restart flag");
            value = x;
        } else if constexpr (std::is_same_v<T, vec3>) {
            field(value.x); field(value.y); field(value.z);
        } else if constexpr (std::is_same_v<T, rotation>) {
            field(value.w); field(value.x); field(value.y); field(value.z);
        } else if constexpr (std::is_same_v<T, mat3>) {
            for (auto& v : value) field(v);
        } else if (!in) {
            line += ',';
            if constexpr (std::is_same_v<T, std::string>) line += value;
            else line += std::to_string(value);
        } else {
            require(cursor < line.size() && line[cursor] == ',', "Missing restart field");
            const auto begin = ++cursor;
            cursor = std::min(line.size(), line.find(',', begin));
            if constexpr (std::is_same_v<T, std::string>) value = line.substr(begin, cursor-begin);
            else {
                const auto end = line.data()+cursor;
                auto parsed = std::from_chars(line.data()+begin, end, value);
                require(parsed.ec == std::errc{} && parsed.ptr == end, "Bad restart field");
            }
        }
    }

    std::string_view begin_record(const std::string& tag)
    {
        if (!in) return line = tag;
        require(bool(std::getline(*in, line)), "Missing restart record " + tag);
        cursor = line.find(',');
        require(cursor != std::string::npos, "Malformed restart record " + tag);
        return std::string_view(line).substr(0, cursor);
    }

    template<class... T> void fields(T&... values)
    {
        (field(values), ...);
        if (in) require(cursor == line.size(), "Extra restart field");
        else *out << line << '\n';
        digest();
    }

    template<class... T> void row(const std::string& tag, T&... values)
    {
        if (in) {
            if (begin_record(tag) != tag) throw std::runtime_error("Expected restart record " + tag);
        } else line = tag;
        fields(values...);
    }

    void finish()
    {
        const auto actual = hash;
        auto expected = actual;
        row("checksum", expected);
        if (in) require(expected == actual &&
                        in->peek() == std::char_traits<char>::eof(), "Bad restart trailer");
    }
};

struct Snapshot {
    Boundary boundary;
    std::string rng;
    int ranks = getSize();
    int csv = 0;
};

void transfer(Archive& ar, Snapshot& snap, Ball_group& s)
{
    auto& a = s.attrs;
    auto& b = snap.boundary;
    int n = a.num_particles, groups = a.num_groups;
    int kind = a.typeSim;
    const bool jkr = a.interactions.models.capabilities().wada_state;
    bool weld = a.weld;
    const int format = snap.csv;
    const auto header = ar.begin_record("DECCO_RESTART_V2");
    const bool legacy = header == "DECCO_RESTART_V1";
    if (legacy) {
        int material = 0;
        bool old_jkr = false;
        ar.fields(snap.csv, snap.ranks, n, groups, kind, material, old_jkr, weld);
        const auto models = old_jkr ? interactions::wada : interactions::linear_vdw;
        require(material == a.interactions.wada.material &&
                models.contact_model == a.interactions.models.contact_model &&
                models.attraction_model == a.interactions.models.attraction_model,
                "V1 restart interaction mismatch");
    } else {
        require(header == "DECCO_RESTART_V2", "Unsupported restart version");
        ar.fields(snap.csv, snap.ranks, n, groups, kind, weld);
    }
    require(snap.csv == format && snap.ranks == getSize() && kind == a.typeSim && weld == a.weld,
            "Restart configuration or MPI size mismatch");
    require(n > 0 && n <= 46341 && (!weld || (groups > 0 && groups <= n)),
            "Bad restart dimensions");
    ar.row("output", b.frames, b.step, b.time, b.trajectory_bytes, b.energy_bytes);
    ar.row("clock", a.dt, a.skip, a.steps, a.dynamicTime, a.simTimeSeconds, a.timeResolution);
    require(b.frames && b.step < std::numeric_limits<Step>::max() &&
            std::isfinite(b.time) && a.dt > 0 && std::isfinite(a.dt) && a.skip,
            "Invalid restart clock");
    if (legacy) {
        int retired_groups_added;
        ar.row("stage", a.seed, a.start_index, a.relax_index, a.num_particles_added,
               retired_groups_added, a.isConnectedFails, a.v_custom, a.spaceRange);
    } else {
        ar.row("stage", a.seed, a.start_index, a.relax_index, a.num_particles_added,
               a.isConnectedFails, a.v_custom, a.spaceRange);
    }
    ar.row("aggregate", a.r_min, a.r_max, a.m_total, a.initial_radius, a.v_collapse,
           a.v_max, a.v_max_prev, a.soc);
    if (legacy) {
        interactions::restart::read_v1_physics(ar, a.interactions, a.G, a.density);
    } else {
        ar.row("physics", a.G, a.density);
        interactions::restart::parameters(ar, a.interactions);
    }
    ar.row("rng", snap.rng);
    if (ar.in) {
        // Reject corrupt dimensions before allocating quadratic storage.
        const Step pairs = Step(n)*(n-1)/2;
        require(ar.bytes >= pairs*(jkr ? 43 : 11) + Step(n)*50,
                "Checkpoint too short for particle count");
        a.num_groups = groups;
        const int added = a.num_particles_added;
        s.allocate_group(n);
        a.num_particles_added = added;
        interactions::allocate_storage(s); // No material or contact initialization on resume.
        a.simTimeElapsed = b.time;
        a.start_step = b.step+1;
        a.mid_sim_restart = true;
        a.num_writes = 0;
        a.data_type = snap.csv ? 1 : 0;
        a.world_rank = getRank();
        a.world_size = getSize();
    }
    for (int i = 0; i < n; ++i) {
        ar.row("particle", s.R[i], s.m[i], s.moi[i], s.group[i], s.pos[i], s.vel[i],
               s.w[i], s.velh[i], s.wh[i], s.acc[i], s.aacc[i]);
        if (jkr) interactions::restart::particle(ar, s.wada, i);
        if (weld) {
            require(s.group[i] >= 0 && s.group[i] < groups, "Bad welded group ID");
            ar.row("offset", s.rigid.offset_body.at(i));
        }
    }
    for (int i = 0; i < a.num_pairs; ++i)
        interactions::restart::pair(ar, s.distances[i], jkr ? &s.wada : nullptr, i);
    auto& r = s.rigid;
    if (weld) for (int g = 0; g < groups; ++g)
        ar.row("body", r.pos.at(g), r.vel.at(g), r.velh.at(g), r.acc.at(g), r.q.at(g),
               r.w.at(g), r.wh.at(g), r.aacc.at(g), r.mass.at(g), r.moi_body.at(g),
               r.moi_inv_body.at(g));
    ar.finish();
}

Constants constants(const Ball_group& s)
{
    Constants result;
    for (int i=0; i<s.attrs.num_particles; ++i)
        result.push_back({std::size_t(i), s.R[i], s.m[i], s.moi[i]});
    return result;
}

Frame frame(const Ball_group& s, Step step, std::optional<Energy> energy = {})
{
    Frame result{step, s.attrs.simTimeElapsed, {}, energy};
    result.particles.reserve(s.attrs.num_particles);
    auto xyz = [](const vec3& v) { return Vector3{v.x,v.y,v.z}; };
    for (int i=0; i<s.attrs.num_particles; ++i)
        result.particles.push_back({std::size_t(i), s.group[i], xyz(s.pos[i]),
                                    xyz(s.vel[i]), xyz(s.w[i])});
    return result;
}

// Pair i belongs to rank i % size. Other ranks may hold stale copies.
// OR with zero preserves NaN payloads and signed zeros exactly.
void gather_pairs(Ball_group& s)
{
#ifdef MPI_ENABLE
    const int ranks = getSize(), rank = getRank();
    if (ranks == 1) return;
    const int width = s.attrs.interactions.models.uses_wada() ? 7 : 1;
    constexpr int chunk = 4096;
    std::vector<Step> send(chunk*width), received(chunk*width);
    for (int start=0; start<s.attrs.num_pairs; start+=chunk) {
        const int n = std::min(chunk, s.attrs.num_pairs-start);
        std::fill(send.begin(), send.end(), 0);
        auto copy = [&](int j, bool reading) {
            const int i = start+j;
            int k = j*width;
            auto field = [&](double& v) {
                if (reading) std::memcpy(&v, &received[k], sizeof v);
                else std::memcpy(&send[k], &v, sizeof v);
                ++k;
            };
            field(s.distances[i]);
            if (s.attrs.interactions.models.uses_wada()) for (int h=2*i; h<2*i+2; ++h) {
                auto& v = s.wada.n_hats[h];
                field(v.x); field(v.y); field(v.z);
            }
        };
        for (int j=0; j<n; ++j) if ((start+j)%ranks == rank) copy(j,false);
        // Each slot has one owner. All other ranks contribute zero bits.
        MPI_Reduce(send.data(), received.data(), n*width, MPI_UINT64_T, MPI_BOR, 0, MPI_COMM_WORLD);
        if (!rank) for (int j=0; j<n; ++j) copy(j,true);
    }
#endif
}

template<class F> void root_only(F action)
{
    std::string error;
    if (!getRank()) {
        try { action(); }
        catch (const std::exception& e) { error = std::string("Restart: ") + e.what(); }
        catch (...) { error = "Restart I/O failed"; }
    }
    MPIsafe_bcast_string(error, 0);
    require(error.empty(), error);
}

void commit(Ball_group& s, Step step, Writer* writer, std::optional<Energy> energy,
            const std::vector<Frame>& pending)
{
    Snapshot snap;
    bool valid = s.attrs.num_particles > 0;
    try {
        interactions::validate_storage(s);
    } catch (const std::logic_error&) {
        valid = false;
    }
    require(MPIsafe_all_true(valid), "Invalid restart storage or models on at least one rank");
    snap.rng = random_engine::shared_rng_state();
    gather_pairs(s);
    root_only([&] {
        require(writer && writer->layout().schema == Schema::v2 && s.attrs.allocated &&
                writer->layout().particle_count == std::size_t(s.attrs.num_particles),
                "Expected matching v2 writer and particles");
        Files files(writer->output_path());
        snap.csv = files.csv;
        auto& b = snap.boundary;
        b.step = step;
        b.time = s.attrs.simTimeElapsed;
        if (!writer->frames_written()) {
            require(!fs::exists(files.restart()), "Existing restart file");
            writer->write_constants(constants(s));
        }
        for (const auto& saved : pending) writer->append_frame(saved);
        writer->append_frame(frame(s, step, energy));
        writer->flush();
        b.frames = writer->frames_written();
        if (files.csv) {
            b.trajectory_bytes = fs::file_size(writer->output_path());
            b.energy_bytes = fs::file_size(files.base+"energy.csv");
        }
        const auto tmp = files.restart()+".tmp";
        std::ofstream out;
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.open(tmp, std::ios::binary | std::ios::trunc);
        Archive ar{nullptr, &out};
        transfer(ar, snap, s);
        out.close();
        // Publish the boundary only after flushing output and closing the archive.
        fs::rename(tmp, files.restart());
    });
}

} // namespace

void save(Ball_group& s, Step step, Writer* writer, std::optional<Energy> energy)
{
    commit(s, step, writer, energy, {});
}

void FrameBuffer::record(Ball_group& s, Step step, const Energy& energy)
{
    const auto& a = s.attrs;
    require(a.output_buffer_frames > 0, "Invalid output buffer size");
    // Only the current step has live RNG, particle and contact history for restart.
    if (step == 0 || step == a.steps - 1 || queued_ + 1 >= a.output_buffer_frames) {
        commit(s, step, writer_, energy, pending_);
        pending_.clear();
        queued_ = 0;
        return;
    }
    root_only([&] { pending_.push_back(frame(s, step, energy)); });
    ++queued_;
}

std::unique_ptr<Writer> resume(Ball_group& s, const std::string& path, bool completed)
{
    Ball_group restored;
    restored.attrs = s.attrs;
    restored.attrs.allocated = false;
    Snapshot snap;
    const auto previous = random_engine::serialize_rng_state();
    bool valid = true;
    std::string error;
    try {
        Files files(path,completed);
        snap.csv = files.csv;
        std::ifstream input(files.restart(), std::ios::binary);
        Archive ar{&input, nullptr};
        ar.bytes = fs::file_size(files.restart());
        transfer(ar, snap, restored);
        random_engine::restore_rng_state(snap.rng);
    } catch (const std::exception& e) {
        valid = false;
        error = e.what();
    }
    valid = MPIsafe_all_true(valid);
    std::unique_ptr<Writer> writer;
    try {
        require(valid, error.empty() ? "Another rank rejected the checkpoint" : error);
        random_engine::shared_rng_state();
        root_only([&] {
            const auto rows = constants(restored);
            const auto expected = frame(restored, snap.boundary.step);
            if (completed) {
                auto reader = open_trajectory(path);
                require(reader->layout().schema == Schema::v2 &&
                        reader->frame_count() == snap.boundary.frames &&
                        restored.attrs.start_step == restored.attrs.steps,
                        "Completed stage has inconsistent output");
                verify_boundary(*reader,snap.boundary,rows,expected);
                return;
            }
            if (snap.csv) writer = resume_csv(path, snap.boundary, rows, expected);
#ifdef HDF5_ENABLE
            else writer = resume_hdf5(path, snap.boundary, rows, expected);
#else
            else throw std::runtime_error("HDF5 support disabled");
#endif
        });
    } catch (...) {
        random_engine::restore_rng_state(previous);
        throw;
    }
    if (completed) {
        restored.attrs.mid_sim_restart = false;
        restored.attrs.start_step = 1;
        restored.attrs.isConnectedFails = 0;
    }
    s = std::move(restored);
    return writer;
}
} // namespace simulation_restart
