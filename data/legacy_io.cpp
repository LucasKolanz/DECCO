/**
 * @file legacy_io.cpp
 * @brief Maps wide CSV rows and flat HDF5 arrays to stage snapshots.
 * @details The factories expose Reader and Writer while the concrete classes stay local to this
 * file. The two readers share one decoder. The two writers share the packing order and the rule
 * that time and energy must occur together.
 * @see @ref decco_data_guide
 * @ingroup decco_data
 */

#include "legacy_io.hpp"
#include "legacy_particle.hpp"
#include "DECCOData.hpp"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <utility>
#ifdef EXPERIMENTAL_FILESYSTEM
#include <experimental/filesystem>
namespace fs = std::experimental::filesystem;
#else
#include <filesystem>
namespace fs = std::filesystem;
#endif

namespace decco::io {
namespace {
/// @brief Flat numeric record in legacy column order.
using Row = std::vector<double>;
/// @brief Limit used for the legacy integer counters and row widths.
constexpr auto max_int = std::numeric_limits<int>::max();

/// @brief Reports malformed input or an incompatible layout as a runtime error.
void require(bool ok, const std::string& message)
{
    if (!ok) throw std::runtime_error(message);
}

/// @brief Rejects an occupied output path before creating any companion files.
void fresh(const std::string& path)
{
    require(!fs::exists(path), "Output already exists: " + path);
}

/**
 * @brief Reconstructs one snapshot from a packed particle row and optional diagnostics.
 * @param[in] row Eleven values per particle in zero-based particle order.
 * @param[in] energy Empty or six values beginning with elapsed time [s].
 * @return A frame with no step field. Time is available only with energy.
 * @see decco::io::legacy_particle()
 */
Frame decode(const Row& row, const Row& energy)
{
    Frame frame;
    if (row.size() % legacy_particle_width)
        throw std::runtime_error("Partial legacy particle record");
    const auto count = row.size()/legacy_particle_width;
    frame.particles.reserve(count);
    for (std::size_t i = 0; i < count; ++i)
        frame.particles.push_back(legacy_particle(row.data()+i*legacy_particle_width,i));
    if (!energy.empty()) {
        frame.time = energy[0];
        frame.energy = Energy{energy[1], energy[2], energy[3], energy[4], energy[5]};
    }
    return frame;
}

/**
 * @brief Holds constants and the number of readable saves shared by both legacy readers.
 * @details The storage-specific subclass locates the requested row and passes it to the common
 * decoder.
 */
class LegacyReader : public Reader {
public:
    /// @brief Returns the storage type and particle count inferred from the constants table.
    Layout layout() const override { return {format_, Schema::legacy, constants.size()}; }
    /// @brief Counts usable particle rows after checking available metadata.
    std::size_t frame_count() const override { return count; }
    /// @brief Copies the cached constants for validation by Reader.
    Constants load_constants() const override { return constants; }
protected:
    /// @brief Records the storage format before the subclass inspects its input.
    explicit LegacyReader(Format format) : format_(format) {}
    Format format_; ///< Backing store for the shared legacy schema.
    Constants constants; ///< Intrinsic properties in particle order.
    std::size_t count = 0; ///< Readable saves, excluding identifiable unused capacity.
};

/**
 * @brief Packs a frame once for either legacy storage format.
 * @details The first save determines whether this stage carries energy. The final store_frame
 * implementation enforces that policy before invoking the backend.
 */
class LegacyWriter : public Writer {
protected:
    /// @brief Initializes the shared writer with the legacy schema and fixed particle count.
    LegacyWriter(Format format, std::size_t n) : Writer({format, Schema::legacy, n}) {}
private:
    std::optional<bool> has_energy; ///< Unset until the first frame establishes the energy policy.

    /**
     * @brief Writes one packed save in the concrete backend.
     * @param[in] particles Packed particle row with eleven values per particle.
     * @param[in] energy Empty or a time and five diagnostics.
     */
    virtual void put(Row& particles, Row& energy) = 0;

    /**
     * @brief Checks diagnostic consistency and constructs the historical column order.
     * @param[in] frame Validated particle state and optional diagnostics.
     * @details Spin components precede linear velocity. Recompute spin magnitude from the components
     * because the shared frame stores only the vector.
     * @throws std::invalid_argument If time and energy disagree or their presence changes.
     */
    void store_frame(const Frame& frame) final
    {
        if (frame.time.has_value() != frame.energy.has_value() ||
            (has_energy && *has_energy != frame.energy.has_value()))
            throw std::invalid_argument("Legacy energy and time must stay aligned");
        Row particles, energy;
        particles.reserve(11 * frame.particles.size());
        for (const auto& p : frame.particles) {
            const auto& x = p.position;
            const auto& w = p.angular_velocity;
            const auto& v = p.velocity;
            particles.insert(particles.end(), {x[0], x[1], x[2], w[0], w[1], w[2],
                std::hypot(w[0], w[1], w[2]), v[0], v[1], v[2], double(p.group_id)});
        }
        if (frame.energy) {
            const auto& e = *frame.energy;
            energy = {*frame.time, e.potential, e.kinetic, e.total,
                      e.momentum_magnitude, e.angular_momentum_magnitude};
        }
        put(particles, energy);
        has_energy = frame.energy.has_value();
    }
};

/// @brief Removes the simData.csv suffix while preserving the stage directory and RELAX marker.
std::string prefix(const std::string& path)
{
    const std::string suffix = "simData.csv";
    require(path.size() >= suffix.size() &&
            path.compare(path.size()-suffix.size(), suffix.size(), suffix) == 0,
            "Expected legacy simData.csv path: " + path);
    return path.substr(0, path.size()-suffix.size());
}

/**
 * @brief Parses exactly one numeric CSV record using the classic locale.
 * @param[in] line Row without its line terminator.
 * @param[in] width Required number of fields.
 * @param[in] path Filename for diagnostics.
 * @return Values in file order.
 * @throws std::runtime_error For invalid fields, delimiters or extra content.
 */
Row parse(const std::string& line, std::size_t width, const std::string& path)
{
    std::istringstream input(line);
    input.imbue(std::locale::classic());
    Row row(width);
    char comma;
    for (std::size_t i = 0; i < width; ++i) {
        if ((i && (!(input >> comma) || comma != ',')) || !(input >> row[i]))
            throw std::runtime_error("Malformed legacy row in " + path);
    }
    input >> std::ws;
    require(input.eof(), "Extra legacy columns in " + path);
    return row;
}

// Index byte positions once. Retain no particle history in memory.
/// @brief Maps a legacy save ordinal to a file position without retaining all particle rows.
struct Table {
    std::string path; ///< Path reopened for each indexed read.
    std::vector<std::streampos> offsets; ///< Locations of nonblank rows following the header.

    /**
     * @brief Builds the index and checks the header and delimiter count.
     * @param[in] name File to index.
     * @param[in] header Expected legacy column names.
     * @param[in] width Expected column count.
     * @details Numeric parsing is deferred until a caller requests the row.
     */
    void index(const std::string& name, std::string header, std::size_t width)
    {
        path = name;
        std::ifstream file(path, std::ios::binary);
        std::string line;
        if (!header.empty() && header.back() == '\n') header.pop_back();
        require(bool(std::getline(file, line)), "Missing CSV header in " + path);
        if (!line.empty() && line.back() == '\r') line.pop_back();
        require(line == header, "Unexpected CSV header in " + path);
        while (file) {
            auto offset = file.tellg();
            if (!std::getline(file, line)) break;
            if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
            require(std::size_t(std::count(line.begin(), line.end(), ',')) == width-1,
                    "Wrong CSV row width in " + path);
            offsets.push_back(offset);
        }
        require(file.eof() && !file.bad(), "Cannot index " + path);
    }

    /**
     * @brief Seeks directly to a saved record and parses its values.
     * @param[in] i Zero-based save ordinal.
     * @param[in] width Expected field count.
     * @return Numeric row at that ordinal.
     */
    Row read(std::size_t i, std::size_t width) const
    {
        std::ifstream file(path, std::ios::binary);
        std::string line;
        file.seekg(offsets.at(i));
        require(bool(std::getline(file, line)), "Cannot read " + path);
        return parse(line, width, path);
    }
};

/**
 * @brief Reads one wide CSV trajectory and its matching companions.
 * @details Constants determine the particle count. When an energy table exists it must contain
 * exactly one row for each trajectory row.
 */
class CsvReader final : public LegacyReader {
    Table trajectory, ///< Index of wide particle rows.
          energy; ///< Index of corresponding diagnostic rows.
public:
    /// @brief Caches constants and builds the indices for one legacy CSV stage.
    explicit CsvReader(const std::string& path) : LegacyReader(Format::csv)
    {
        const auto base = prefix(path);
        const auto name = base + "constants.csv";
        std::ifstream file(name);
        std::string line;
        while (std::getline(file, line)) {
            if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
            auto row = parse(line, 3, name);
            constants.push_back({constants.size(), row[0], row[1], row[2]});
        }
        require(file.eof() && !file.bad() && !constants.empty() && constants.size() <= max_int/11,
                "Invalid or missing constants: " + name);
        CSVHandler headers;
        trajectory.index(path, headers.genSimDataMetaData(constants.size()), 11*constants.size());
        count = trajectory.offsets.size();
        if (fs::exists(base + "energy.csv")) {
            energy.index(base + "energy.csv", headers.genEnergyMetaData(), 6);
            require(energy.offsets.size() == count, "Legacy energy and trajectory counts differ");
        }
    }

    /**
     * @brief Joins trajectory and optional energy by save ordinal.
     * @param[in] i Validated ordinal.
     * @return Decoded frame with any available diagnostics.
     */
    Frame load_frame(std::size_t i) const override
    {
        return decode(trajectory.read(i, 11*constants.size()),
                      energy.offsets.empty() ? Row{} : energy.read(i, 6));
    }
};

/// @brief Opens an append stream with exceptions and enough digits to round-trip doubles.
void open_output(std::ofstream& file, const std::string& path)
{
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file.imbue(std::locale::classic());
    file.open(path, std::ios::app);
    file << std::setprecision(std::numeric_limits<double>::max_digits10);
}

/// @brief Writes one comma-delimited numeric record with a final newline.
void write_row(std::ofstream& file, const Row& row)
{
    for (std::size_t i = 0; i < row.size(); ++i)
        file << row[i] << (i+1 == row.size() ? '\n' : ',');
}

/// @brief Writes wide CSV rows and creates the optional energy file on first use.
class CsvWriter final : public LegacyWriter {
    std::string base; ///< Stage prefix shared by the three filenames.
    std::ofstream trajectory, ///< Stream for particle states.
                  energy; ///< Stream for diagnostics.
public:
    /// @brief Checks that no output name in the stage is already occupied.
    CsvWriter(const std::string& path, std::size_t n)
        : LegacyWriter(Format::csv, n), base(prefix(path))
    {
        fresh(path);
        fresh(base + "constants.csv");
        fresh(base + "energy.csv");
    }

    /**
     * @brief Writes headerless constants and initializes the trajectory header.
     * @param[in] rows One radius, mass and inertia record per particle.
     */
    void store_constants(const Constants& rows) override
    {
        std::ofstream file;
        open_output(file, base + "constants.csv");
        for (const auto& c : rows) write_row(file, {c.radius, c.mass, c.moment_of_inertia});
        file.close();
        open_output(trajectory, base + "simData.csv");
        trajectory << CSVHandler().genSimDataMetaData(rows.size());
    }

    /**
     * @brief Appends a matching diagnostic row when supplied and a complete trajectory row.
     * @param[in] particles Packed particle data.
     * @param[in] values Optional time and diagnostics.
     */
    void put(Row& particles, Row& values) override
    {
        if (!values.empty()) {
            if (!energy.is_open()) {
                open_output(energy, base + "energy.csv");
                energy << CSVHandler().genEnergyMetaData();
            }
            write_row(energy, values);
        }
        write_row(trajectory, particles);
    }

    /// @brief Flushes both active streams, including energy only when opened.
    void flush() override
    {
        if (trajectory.is_open()) trajectory.flush();
        if (energy.is_open()) energy.flush();
    }
};

#ifdef HDF5_ENABLE
/// @brief Tests whether an HDF5 link exists and distinguishes lookup failure from absence.
bool present(const H5::H5File& file, const char* name)
{
    const auto result = H5Lexists(file.getId(), name, H5P_DEFAULT);
    require(result >= 0, "Cannot inspect HDF5 dataset");
    return result > 0;
}

/// @brief Checks for a one-dimensional dataset and returns its element count.
hsize_t length(const H5::DataSet& data)
{
    auto space = data.getSpace();
    require(space.getSimpleExtentNdims() == 1, "Expected flat legacy dataset");
    hsize_t size;
    space.getSimpleExtentDims(&size);
    return size;
}

/**
 * @brief Reads a contiguous range of doubles from a flat dataset.
 * @param[in] data Borrowed open dataset.
 * @param[in] offset Starting element index.
 * @param[in] width Number of elements in the record.
 * @return An owning copy of the selected values.
 */
Row slice(const H5::DataSet& data, hsize_t offset, hsize_t width)
{
    Row row(width);
    auto space = data.getSpace();
    space.selectHyperslab(H5S_SELECT_SET, &width, &offset);
    data.read(row.data(), H5::PredType::NATIVE_DOUBLE, H5::DataSpace(1, &width), space);
    return row;
}

/**
 * @brief Reads legacy HDF5 records using their flat element offsets.
 * @details The writes dataset bounds the visible prefix. For older files without it, skip trailing
 * records whose first coordinate is NaN.
 */
class H5Reader final : public LegacyReader {
    H5::H5File file; ///< Read-only stage file.
    std::optional<H5::DataSet> trajectory, ///< Open simData handle when available.
                               energy; ///< Optional energy dataset handle.
public:
    /// @brief Checks the constants extent, trajectory width, usable count and optional energy length.
    explicit H5Reader(const std::string& path)
        : LegacyReader(Format::hdf5), file(path, H5F_ACC_RDONLY)
    {
        auto data = file.openDataSet("constants");
        const auto size = length(data);
        require(size && size%3 == 0 && size/3 <= max_int/11, "Invalid constants extent");
        auto values = slice(data, 0, size);
        for (std::size_t i = 0; i < size; i += 3)
            constants.push_back({i/3, values[i], values[i+1], values[i+2]});

        const auto width = 11*constants.size();
        if (present(file, "simData")) {
            trajectory.emplace(file.openDataSet("simData"));
            const auto n = length(*trajectory);
            require(n%width == 0, "Partial HDF5 particle frame");
            count = n/width;
        }
        if (present(file, "writes")) {
            auto writes = file.openDataSet("writes");
            require(writes.getSpace().getSimpleExtentNpoints() == 1 &&
                    writes.getTypeClass() == H5T_INTEGER, "Invalid writes dataset");
            int saved;
            writes.read(&saved, H5::PredType::NATIVE_INT);
            require(saved >= 0 && std::size_t(saved) <= count, "Invalid HDF5 write count");
            count = saved;
        } else if (count) {
            // Older fixed datasets can have an unwritten NaN tail.
            while (count && std::isnan(slice(*trajectory, (count-1)*width, 1)[0])) --count;
        }
        if (present(file, "energy")) {
            energy.emplace(file.openDataSet("energy"));
            const auto n = length(*energy);
            require(n%6 == 0 && n/6 >= count, "Incomplete HDF5 energy data");
        }
    }

    /**
     * @brief Extracts one particle row and any matching six-element energy row.
     * @param[in] i Validated save ordinal.
     * @return Decoded snapshot.
     */
    Frame load_frame(std::size_t i) const override
    {
        const auto width = 11*constants.size();
        return decode(slice(*trajectory, i*width, width),
                      energy ? slice(*energy, i*6, 6) : Row{});
    }
};

/// @brief Attaches a variable-length scalar string to a legacy dataset.
void attribute(H5::DataSet& data, const char* name, const std::string& value)
{
    H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
    auto attr = data.createAttribute(name, type, H5::DataSpace(H5S_SCALAR));
    attr.write(type, value);
}

/// @brief Appends flat HDF5 records and publishes the writes counter last.
class H5Writer final : public LegacyWriter {
    H5::H5File file; ///< Exclusively created stage file.
    LegacyOptions options; ///< Capacity and optional simulation metadata.
    HDF5Handler headers; ///< Source of the legacy column descriptions.
    int saved = 0; ///< Completed saves and next record index.

    /**
     * @brief Places one packed record at the current save ordinal.
     * @param[in] name Dataset name.
     * @param[in] row Values for one save.
     * @param[in] metadata Column description attached at dataset creation.
     * @details The first write creates the dataset. Later writes extend it only for dynamic capacity.
     * Particle and energy rows share the ordinal but have different widths.
     */
    void append(const char* name, const Row& row, const std::string& metadata)
    {
        const hsize_t width = row.size();
        const hsize_t start = width*saved;
        const hsize_t end = start+width;
        if (!saved) {
            const hsize_t limit = options.capacity ? width*options.capacity : H5S_UNLIMITED;
            const hsize_t size = options.capacity ? limit : width;
            H5::DSetCreatPropList props;
            const double pad = std::numeric_limits<double>::quiet_NaN();
            props.setFillValue(H5::PredType::NATIVE_DOUBLE, &pad);
            if (!options.capacity) {
                const auto chunk = std::min<hsize_t>(width, 8192);
                props.setChunk(1, &chunk);
            }
            auto dataset = file.createDataSet(name, H5::PredType::NATIVE_DOUBLE,
                                               H5::DataSpace(1, &size, &limit), props);
            attribute(dataset, "metadata", metadata);
        }
        auto dataset = file.openDataSet(name);
        if (saved && !options.capacity) dataset.extend(&end);
        auto space = dataset.getSpace();
        space.selectHyperslab(H5S_SELECT_SET, &width, &start);
        dataset.write(row.data(), H5::PredType::NATIVE_DOUBLE, H5::DataSpace(1, &width), space);
    }

public:
    /// @brief Creates a new HDF5 file with the selected legacy storage options.
    H5Writer(const std::string& path, std::size_t n, LegacyOptions opts)
        : LegacyWriter(Format::hdf5, n), file(path, H5F_ACC_EXCL), options(std::move(opts)) {}

    /**
     * @brief Initializes the constants dataset, attributes and zero write count.
     * @param[in] rows Stage constants in particle order.
     */
    void store_constants(const Constants& rows) override
    {
        Row values;
        for (const auto& c : rows)
            values.insert(values.end(), {c.radius, c.mass, c.moment_of_inertia});
        const hsize_t size = values.size();
        auto data = file.createDataSet("constants", H5::PredType::NATIVE_DOUBLE,
                                       H5::DataSpace(1, &size));
        data.write(values.data(), H5::PredType::NATIVE_DOUBLE);
        attribute(data, "metadata", headers.genConstantsMetaData(3));
        if (!options.sim_info.empty()) attribute(data, "sim_info", options.sim_info);
        auto writes = file.createDataSet("writes", H5::PredType::NATIVE_INT,
                                         H5::DataSpace(H5S_SCALAR));
        writes.write(&saved, H5::PredType::NATIVE_INT);
    }

    /**
     * @brief Writes both records before advancing the visible save count.
     * @param[in] particles Packed trajectory row.
     * @param[in] energy Optional diagnostic row.
     * @throws std::length_error If capacity or the legacy integer counter is exhausted.
     */
    void put(Row& particles, Row& energy) override
    {
        if (saved == max_int || (options.capacity && std::size_t(saved) >= options.capacity))
            throw std::length_error("Legacy HDF5 capacity exhausted");
        append("simData", particles, headers.genSimDataMetaData(particles.size()));
        if (!energy.empty()) append("energy", energy, headers.genEnergyMetaData(6));
        const int next = saved+1;
        file.openDataSet("writes").write(&next, H5::PredType::NATIVE_INT);
        saved = next;
    }

    /// @brief Flushes all open datasets in the file.
    void flush() override { file.flush(H5F_SCOPE_GLOBAL); }
};
#endif

/// @brief Selects the CSV implementation or validates a legacy HDF5 extension.
bool csv_path(const std::string& path)
{
    const auto ext = fs::path(path).extension().string();
    if (ext == ".csv") return true;
    if (ext != ".h5" && ext != ".hdf5")
        throw std::invalid_argument("Unknown legacy extension: " + path);
    return false;
}
} // namespace

std::unique_ptr<Reader> open_legacy(const std::string& path)
{
    if (csv_path(path)) return std::make_unique<CsvReader>(path);
#ifdef HDF5_ENABLE
    return std::make_unique<H5Reader>(path);
#else
    throw std::runtime_error("HDF5 support is disabled");
#endif
}

std::unique_ptr<Writer> create_legacy(const std::string& path, std::size_t n,
                                      LegacyOptions options)
{
    if (!n || n > max_int/11 || options.capacity > max_int)
        throw std::invalid_argument("Invalid legacy particle count or capacity");
    if (csv_path(path)) {
        if (options.capacity || !options.sim_info.empty())
            throw std::invalid_argument("HDF5 options supplied for CSV");
        return std::make_unique<CsvWriter>(path, n);
    }
#ifdef HDF5_ENABLE
    fresh(path);
    return std::make_unique<H5Writer>(path, n, std::move(options));
#else
    throw std::runtime_error("HDF5 support is disabled");
#endif
}
} // namespace decco::io
