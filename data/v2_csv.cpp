/**
 * @file v2_csv.cpp
 * @brief Indexes particle blocks by byte offset and matches optional energy rows by step and time.
 * @details The reader caches constants and one offset per saved step. A second scan joins optional
 * diagnostics by clock. During resume the scans stop at the two checkpointed byte offsets before
 * any file is shortened.
 * @see @ref decco_data_guide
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
/// @brief Required column order for v2 constants.
constexpr auto particles_header = "particle_id,radius,mass,moment_of_inertia";
/// @brief Required column order for a v2 particle state.
constexpr auto trajectory_header = "step,time,particle_id,group_id,x,y,z,vx,vy,vz,wx,wy,wz";
/// @brief Required column order for v2 diagnostics.
constexpr auto energy_header =
    "step,time,potential,kinetic,total,momentum_magnitude,angular_momentum_magnitude";

/// @brief Derives all three companion paths from the primary trajectory filename.
struct Paths {
    std::string particles, ///< Particle constants path.
                trajectory, ///< Primary trajectory path.
                energy; ///< Energy table path.

    /// @brief Checks the trajectory suffix and preserves the prefix for each companion.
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

/**
 * @brief Reserves a new file exclusively and writes the exact column header.
 * @param[out] out Stream opened for subsequent numeric rows.
 * @param[in] name Unused path.
 * @param[in] header Column names without a trailing newline.
 */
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

/**
 * @brief Writes v2 particle blocks and optional diagnostics as separate CSV tables.
 * @details Fresh stages initialize all three tables. A resumed writer preserves constants and reopens
 * the two growing files at verified offsets.
 */
class CsvWriter final : public Writer {
    Paths paths; ///< Paths for this stage.
    std::ofstream trajectory, ///< Stream for particle states.
                  energy; ///< Stream for diagnostics.

    /**
     * @brief Writes the particle table and creates both time-dependent headers.
     * @param[in] rows Intrinsic properties in ID order.
     */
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

    /**
     * @brief Writes one block with a common clock and at most one diagnostic row.
     * @param[in] f Complete v2 snapshot in particle order.
     */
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
    /// @brief Rejects an empty stage or existing companion before the first write.
    CsvWriter(const std::string& path, std::size_t n)
        : Writer({Format::csv, Schema::v2, n}), paths(path)
    {
        if (!n) throw std::invalid_argument("Expected at least one particle");
        for (const auto& name : {paths.particles, paths.trajectory, paths.energy})
            if (fs::exists(name)) throw std::runtime_error("Output already exists: " + name);
    }

    /// @brief Returns the primary filename used to derive restart paths.
    std::string output_path() const override { return paths.trajectory; }

    /**
     * @brief Reopens both growing CSV files at the checkpoint boundary.
     * @param[in] path Primary CSV filename.
     * @param[in] n Particle count.
     * @param[in] b Previously validated checkpoint boundary.
     * @warning Resizes the files before opening them for append. Validate the prefix first.
     */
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

    /// @brief Flushes both streams before Collider measures their byte lengths.
    void flush() override
    {
        if (trajectory.is_open()) trajectory.flush();
        if (energy.is_open()) energy.flush();
    }
};

// These tables contain only numeric fields. Parse integers directly so step
// numbers above 2^53 never pass through a floating-point conversion.
/**
 * @brief Parses numeric records with file and line diagnostics.
 * @details Binary stream positions provide stable offsets for indexed reads. A nonzero limit bounds a
 * restart scan to the committed prefix.
 */
class Input {
    std::string path, ///< Source filename for diagnostics.
                line; ///< Current record without the line terminator.
    std::ifstream file; ///< Binary input stream used for byte positioning.
    std::size_t number = 0; ///< Current source line for diagnostics.
    std::istringstream fields; ///< Reusable parser imbued with the classic locale.
    std::uintmax_t limit; ///< Exclusive byte boundary, or zero to read the entire file.

    /**
     * @brief Reads a numeric field and rejects a leading minus for unsigned values.
     * @tparam T Destination numeric type.
     * @param[out] value Parsed value.
     */
    template<class T> void field(T& value)
    {
        if constexpr (std::is_unsigned_v<T>) {
            if (fields.peek() == '-') fail("Negative ID or step");
        }
        if (!(fields >> value)) fail("Invalid numeric field");
    }

    /**
     * @brief Consumes a required comma and parses the next numeric field.
     * @tparam T Destination numeric type.
     * @param[out] value Parsed value.
     */
    template<class T> void next_field(T& value)
    {
        if (fields.get() != ',') fail("Expected comma");
        field(value);
    }

public:
    /**
     * @brief Checks the header before exposing data rows.
     * @param[in] name Source filename.
     * @param[in] header Exact column names.
     * @param[in] end Exclusive byte limit for recovery, or zero for normal reads.
     */
    Input(const std::string& name, const char* header, std::uintmax_t end = 0)
        : path(name), file(path, std::ios::binary), limit(end)
    {
        fields.imbue(std::locale::classic());
        fields >> std::noskipws;
        if (!next() || line != header) fail("Missing or invalid header");
    }

    /// @brief Throws a parse error with the source path and current line.
    [[noreturn]] void fail(const char* message) const
    {
        throw std::runtime_error(path + ":" + std::to_string(number) + ": " + message);
    }

    /**
     * @brief Advances to the next record within the selected prefix.
     * @return False at the saved boundary or clean end of file.
     * @throws std::runtime_error For a read failure or an invalid saved offset.
     */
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

    /// @brief Returns the byte position to remember before reading a particle block.
    std::streampos position() { return file.tellg(); }
    /**
     * @brief Repositions the stream and restores the diagnostic line counter.
     * @param[in] pos Offset of the next row.
     * @param[in] rows Number of preceding data rows, excluding the header.
     */
    void seek(std::streampos pos, std::size_t rows)
    {
        file.clear();
        file.seekg(pos);
        number = rows + 1;
        if (!file) fail("Seek failed");
    }

    /**
     * @brief Parses the current record into a fixed sequence of destinations.
     * @tparam T Type of the first field.
     * @tparam Rest Remaining field types.
     * @param[out] first First column.
     * @param[out] rest Remaining columns in file order.
     * @details Trailing fields are rejected to detect incompatible layouts.
     */
    template<class T, class... Rest> void parse(T& first, Rest&... rest)
    {
        fields.clear();
        fields.str(line);
        field(first);
        (next_field(rest), ...);
        if (!fields.eof() && fields.peek() != EOF) fail("Extra columns");
    }
};

/// @brief Represents an indexed particle block and its optional diagnostics.
struct Save {
    std::streampos offset; ///< Location of the first particle row.
    Step step; ///< Integration step used to match diagnostics.
    double time; ///< Elapsed simulation time [s].
    std::optional<Energy> energy; ///< Diagnostics present at this clock, if any.
};

/**
 * @brief Parses one particle and returns its repeated clock fields.
 * @param[in,out] input Parser positioned on the current record.
 * @param[out] step Integration step.
 * @param[out] time Elapsed time [s].
 * @param[in] id Expected particle index in this block.
 * @return Decoded particle with matching ID.
 */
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

/**
 * @brief Indexes blocks once and reads particle values on demand.
 * @details The index holds one entry per save. Particle rows are reread from the file when requested,
 * so the source must remain unchanged.
 */
class CsvReader final : public Reader {
    Paths paths; ///< Input filenames derived from the primary path.
    Constants constants; ///< Cached stage constants.
    std::vector<Save> saves; ///< Block positions and clocks in save order.

    /**
     * @brief Validates each full particle block before recording its offset.
     * @param[in] limit Committed trajectory length [bytes], or zero for all records.
     * @details IDs restart at zero in each block. Step and time must agree within a block and steps
     * must increase between blocks.
     */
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

    /**
     * @brief Joins sparse energy rows to matching trajectory clocks in one forward pass.
     * @param[in] limit Committed energy length [bytes], or zero for all records.
     * @details Advancing past each match rejects duplicates and out-of-order entries. An absent file
     * leaves all energy values unset.
     */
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

    /// @brief Copies the particle table already checked at open time.
    Constants load_constants() const override { return constants; }

    /**
     * @brief Seeks to one save and checks the clock again while decoding the block.
     * @param[in] index Validated save ordinal.
     * @return Full snapshot including diagnostics when available.
     */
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
    /// @brief Reads constants and indexes the trajectory and optional energy prefix.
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

    /// @brief Reports v2 CSV storage and the particle count from the constants table.
    Layout layout() const override { return {Format::csv, Schema::v2, constants.size()}; }
    /// @brief Counts validated particle blocks independently of energy availability.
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
