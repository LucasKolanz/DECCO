/**
 * @file v2_csv.cpp
 * @brief Indexes particle blocks by byte offset and matches optional energy rows by step and time.
 * @ingroup decco_data
 */

#include "resume.hpp"
#include "v2_csv.hpp"
#include <type_traits>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#ifdef EXPERIMENTAL_FILESYSTEM
#include <experimental/filesystem>
namespace fs = std::experimental::filesystem;
#else
#include <filesystem>
namespace fs = std::filesystem;
#endif

namespace decco::io {
namespace {
constexpr auto particles_header = "particle_id,radius,mass,moment_of_inertia";
constexpr auto trajectory_header = "step,time,particle_id,group_id,x,y,z,vx,vy,vz,wx,wy,wz";
constexpr auto energy_header =
    "step,time,potential,kinetic,total,momentum_magnitude,angular_momentum_magnitude";

struct Paths {
    std::string particles, trajectory, energy;
    explicit Paths(const std::string& path) : trajectory(path)
    {
        const std::string suffix = "trajectory.csv";
        if (path.size() <= suffix.size() ||
            path.compare(path.size()-suffix.size(), suffix.size(), suffix))
            throw std::invalid_argument("Expected a prefixed trajectory.csv path");
        const auto base = path.substr(0, path.size()-suffix.size());
        particles = base + "particles.csv";
        energy = base + "energy.csv";
    }
};

void output(std::ofstream& out, const std::string& name, const char* header)
{
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.imbue(std::locale::classic());
    // Reserve the name exclusively even if another writer opened after construction.
    auto* created = std::fopen(name.c_str(), "wx");
    if (!created || std::fclose(created) != 0)
        throw std::runtime_error("Cannot create new CSV file: " + name);
    out.open(name, std::ios::app);
    out << std::setprecision(std::numeric_limits<double>::max_digits10) << header << '\n';
}

class CsvWriter final : public Writer {
    Paths paths;
    std::ofstream trajectory, energy;

    void store_constants(const Constants& rows) override
    {
        std::ofstream file;
        output(file, paths.particles, particles_header);
        for (const auto& c : rows)
            file << c.particle_id << ',' << c.radius << ',' << c.mass << ','
                 << c.moment_of_inertia << '\n';
        file.close();
        output(trajectory, paths.trajectory, trajectory_header);
        output(energy, paths.energy, energy_header);
    }

    void store_frame(const Frame& f) override
    {
        for (const auto& p : f.particles) {
            trajectory << *f.step << ',' << *f.time << ',' << p.particle_id << ',' << p.group_id;
            for (double x : p.position) trajectory << ',' << x;
            for (double v : p.velocity) trajectory << ',' << v;
            for (double w : p.angular_velocity) trajectory << ',' << w;
            trajectory << '\n';
        }
        if (f.energy) {
            const auto& e = *f.energy;
            energy << *f.step << ',' << *f.time << ',' << e.potential << ',' << e.kinetic
                   << ',' << e.total << ',' << e.momentum_magnitude << ','
                   << e.angular_momentum_magnitude << '\n';
        }
    }

public:
    CsvWriter(const std::string& path, std::size_t n)
        : Writer({Format::csv, Schema::v2, n}), paths(path)
    {
        if (!n) throw std::invalid_argument("Expected at least one particle");
        for (const auto& name : {paths.particles, paths.trajectory, paths.energy})
            if (fs::exists(name)) throw std::runtime_error("Output already exists: " + name);
    }

    std::string output_path() const override { return paths.trajectory; }

    CsvWriter(const std::string& path, std::size_t n, const Boundary& b)
        : Writer({Format::csv, Schema::v2, n}, b.step, b.frames), paths(path)
    {
        auto reopen = [](std::ofstream& out, const std::string& name, std::uintmax_t size) {
            out.exceptions(std::ios::failbit | std::ios::badbit);
            out.imbue(std::locale::classic());
            fs::resize_file(name, size);
            out.open(name, std::ios::app);
            out << std::setprecision(std::numeric_limits<double>::max_digits10);
        };
        reopen(trajectory, paths.trajectory, b.trajectory_bytes);
        reopen(energy, paths.energy, b.energy_bytes);
    }

    void flush() override
    {
        if (trajectory.is_open()) trajectory.flush();
        if (energy.is_open()) energy.flush();
    }
};

// These tables contain only numeric fields. Parse integers directly so step
// numbers above 2^53 never pass through a floating-point conversion.
class Input {
    std::string path, line;
    std::ifstream file;
    std::size_t number = 0;
    std::istringstream fields;
    std::uintmax_t limit;

    template<class T> void field(T& value)
    {
        if constexpr (std::is_unsigned_v<T>) {
            if (fields.peek() == '-') fail("Negative ID or step");
        }
        if (!(fields >> value)) fail("Invalid numeric field");
    }

    template<class T> void next_field(T& value)
    {
        if (fields.get() != ',') fail("Expected comma");
        field(value);
    }

public:
    Input(const std::string& name, const char* header, std::uintmax_t end = 0)
        : path(name), file(path, std::ios::binary), limit(end)
    {
        fields.imbue(std::locale::classic());
        fields >> std::noskipws;
        if (!next() || line != header) fail("Missing or invalid header");
    }

    [[noreturn]] void fail(const char* message) const
    {
        throw std::runtime_error(path + ":" + std::to_string(number) + ": " + message);
    }

    bool next()
    {
        if (limit) {
            const std::streamoff here = file.tellg();
            if (here < 0 || std::uintmax_t(here) > limit) fail("Invalid saved byte offset");
            if (std::uintmax_t(here) == limit) return false;
        }
        ++number;
        if (std::getline(file, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            return true;
        }
        if (!file.eof() || file.bad()) fail("Read failed");
        return false;
    }

    std::streampos position() { return file.tellg(); }
    void seek(std::streampos pos, std::size_t rows)
    {
        file.clear();
        file.seekg(pos);
        number = rows + 1;
        if (!file) fail("Seek failed");
    }

    template<class T, class... Rest> void parse(T& first, Rest&... rest)
    {
        fields.clear();
        fields.str(line);
        field(first);
        (next_field(rest), ...);
        if (!fields.eof() && fields.peek() != EOF) fail("Extra columns");
    }
};

struct Save {
    std::streampos offset;
    Step step;
    double time;
    std::optional<Energy> energy;
};

ParticleState particle(Input& input, Step& step, double& time, std::size_t id)
{
    ParticleState p{};
    auto& x = p.position;
    auto& v = p.velocity;
    auto& w = p.angular_velocity;
    input.parse(step, time, p.particle_id, p.group_id,
                x[0], x[1], x[2], v[0], v[1], v[2], w[0], w[1], w[2]);
    if (p.particle_id != id) input.fail("Unexpected particle ID");
    return p;
}

class CsvReader final : public Reader {
    Paths paths;
    Constants constants;
    std::vector<Save> saves;

    void index_trajectory(std::uintmax_t limit)
    {
        Input input(paths.trajectory, trajectory_header, limit);
        while (true) {
            Save save{};
            save.offset = input.position();
            if (!input.next()) break;
            particle(input, save.step, save.time, 0);
            if (!saves.empty() && save.step <= saves.back().step)
                input.fail("Steps must increase");
            for (std::size_t i = 1; i < constants.size(); ++i) {
                if (!input.next()) input.fail("Incomplete saved step");
                Step step;
                double time;
                particle(input, step, time, i);
                if (step != save.step || time != save.time) input.fail("Mixed steps or times");
            }
            saves.push_back(save);
        }
    }

    void load_energy(std::uintmax_t limit)
    {
        if (!fs::exists(paths.energy)) return;
        Input input(paths.energy, energy_header, limit);
        std::size_t i = 0;
        while (input.next()) {
            Step step;
            double time;
            Energy e;
            input.parse(step, time, e.potential, e.kinetic, e.total,
                        e.momentum_magnitude, e.angular_momentum_magnitude);
            while (i < saves.size() && saves[i].step < step) ++i;
            if (i == saves.size() || saves[i].step != step || saves[i].time != time)
                input.fail("Energy does not match a unique saved step in order");
            saves[i++].energy = e;
        }
    }

    Constants load_constants() const override { return constants; }

    Frame load_frame(std::size_t index) const override
    {
        const auto& save = saves.at(index);
        Input input(paths.trajectory, trajectory_header);
        input.seek(save.offset, index*constants.size());
        Frame frame{save.step, save.time, {}, save.energy};
        frame.particles.reserve(constants.size());
        for (std::size_t i = 0; i < constants.size(); ++i) {
            Step step;
            double time;
            if (!input.next()) input.fail("Incomplete saved step");
            frame.particles.push_back(particle(input, step, time, i));
            if (step != save.step || time != save.time) input.fail("Trajectory changed");
        }
        return frame;
    }

public:
    explicit CsvReader(const std::string& path, Boundary b = {}) : paths(path)
    {
        Input input(paths.particles, particles_header);
        while (input.next()) {
            ParticleConstants c;
            input.parse(c.particle_id, c.radius, c.mass, c.moment_of_inertia);
            if (c.particle_id != constants.size()) input.fail("Unexpected particle ID");
            constants.push_back(c);
        }
        if (constants.empty()) input.fail("Empty particle table");
        index_trajectory(b.trajectory_bytes);
        load_energy(b.energy_bytes);
    }

    Layout layout() const override { return {Format::csv, Schema::v2, constants.size()}; }
    std::size_t frame_count() const override { return saves.size(); }
};
} // namespace

std::unique_ptr<Writer> resume_csv(const std::string& path, const Boundary& b,
                                   const Constants& constants, const Frame& frame)
{
    Paths paths(path);
    if (!b.trajectory_bytes || !b.energy_bytes ||
        fs::file_size(path) < b.trajectory_bytes || fs::file_size(paths.energy) < b.energy_bytes)
        throw std::runtime_error("Missing committed CSV data");
    CsvReader reader(path, b);
    if (reader.frame_count() != b.frames) throw std::runtime_error("CSV frame count mismatch");
    // Validate the saved prefix before the append constructor shortens either file.
    verify_boundary(reader, b, constants, frame);
    return std::make_unique<CsvWriter>(path, constants.size(), b);
}

std::unique_ptr<Reader> open_v2_csv(const std::string& path)
{
    return std::make_unique<CsvReader>(path);
}

std::unique_ptr<Writer> create_v2_csv(const std::string& path, std::size_t n)
{
    return std::make_unique<CsvWriter>(path, n);
}
} // namespace decco::io
