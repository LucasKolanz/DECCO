#include "legacy_io.hpp"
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
using Row = std::vector<double>;
constexpr auto max_int = std::numeric_limits<int>::max();

void require(bool ok, const std::string& message)
{
    if (!ok) throw std::runtime_error(message);
}

void fresh(const std::string& path)
{
    require(!fs::exists(path), "Output already exists: " + path);
}

Frame decode(const Row& row, const Row& energy)
{
    Frame frame;
    frame.particles.reserve(row.size()/11);
    for (std::size_t i = 0; i < row.size(); i += 11) {
        const double group = row[i+10];
        require(group >= std::numeric_limits<int>::min() && group <= max_int &&
                std::trunc(group) == group, "Invalid legacy group ID");
        frame.particles.push_back({i/11, static_cast<int>(group),
            {row[i], row[i+1], row[i+2]},
            {row[i+7], row[i+8], row[i+9]},
            {row[i+3], row[i+4], row[i+5]}});
    }
    if (!energy.empty()) {
        frame.time = energy[0];
        frame.energy = Energy{energy[1], energy[2], energy[3], energy[4], energy[5]};
    }
    return frame;
}

class LegacyReader : public Reader {
public:
    Layout layout() const override { return {format_, Schema::legacy, constants.size()}; }
    std::size_t frame_count() const override { return count; }
    Constants load_constants() const override { return constants; }
protected:
    explicit LegacyReader(Format format) : format_(format) {}
    Format format_;
    Constants constants;
    std::size_t count = 0;
};

class LegacyWriter : public Writer {
protected:
    LegacyWriter(Format format, std::size_t n) : Writer({format, Schema::legacy, n}) {}
private:
    std::optional<bool> has_energy;
    virtual void put(Row& particles, Row& energy) = 0;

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

std::string prefix(const std::string& path)
{
    const std::string suffix = "simData.csv";
    require(path.size() >= suffix.size() &&
            path.compare(path.size()-suffix.size(), suffix.size(), suffix) == 0,
            "Expected legacy simData.csv path: " + path);
    return path.substr(0, path.size()-suffix.size());
}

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
struct Table {
    std::string path;
    std::vector<std::streampos> offsets;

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

    Row read(std::size_t i, std::size_t width) const
    {
        std::ifstream file(path, std::ios::binary);
        std::string line;
        file.seekg(offsets.at(i));
        require(bool(std::getline(file, line)), "Cannot read " + path);
        return parse(line, width, path);
    }
};

class CsvReader final : public LegacyReader {
    Table trajectory, energy;
public:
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

    Frame load_frame(std::size_t i) const override
    {
        return decode(trajectory.read(i, 11*constants.size()),
                      energy.offsets.empty() ? Row{} : energy.read(i, 6));
    }
};

void open_output(std::ofstream& file, const std::string& path)
{
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file.imbue(std::locale::classic());
    file.open(path, std::ios::app);
    file << std::setprecision(std::numeric_limits<double>::max_digits10);
}

void write_row(std::ofstream& file, const Row& row)
{
    for (std::size_t i = 0; i < row.size(); ++i)
        file << row[i] << (i+1 == row.size() ? '\n' : ',');
}

class CsvWriter final : public LegacyWriter {
    std::string base;
    std::ofstream trajectory, energy;
public:
    CsvWriter(const std::string& path, std::size_t n)
        : LegacyWriter(Format::csv, n), base(prefix(path))
    {
        fresh(path);
        fresh(base + "constants.csv");
        fresh(base + "energy.csv");
    }

    void store_constants(const Constants& rows) override
    {
        std::ofstream file;
        open_output(file, base + "constants.csv");
        for (const auto& c : rows) write_row(file, {c.radius, c.mass, c.moment_of_inertia});
        file.close();
        open_output(trajectory, base + "simData.csv");
        trajectory << CSVHandler().genSimDataMetaData(rows.size());
    }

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

    void flush() override
    {
        if (trajectory.is_open()) trajectory.flush();
        if (energy.is_open()) energy.flush();
    }
};

#ifdef HDF5_ENABLE
bool present(const H5::H5File& file, const char* name)
{
    const auto result = H5Lexists(file.getId(), name, H5P_DEFAULT);
    require(result >= 0, "Cannot inspect HDF5 dataset");
    return result > 0;
}

hsize_t length(const H5::DataSet& data)
{
    auto space = data.getSpace();
    require(space.getSimpleExtentNdims() == 1, "Expected flat legacy dataset");
    hsize_t size;
    space.getSimpleExtentDims(&size);
    return size;
}

Row slice(const H5::DataSet& data, hsize_t offset, hsize_t width)
{
    Row row(width);
    auto space = data.getSpace();
    space.selectHyperslab(H5S_SELECT_SET, &width, &offset);
    data.read(row.data(), H5::PredType::NATIVE_DOUBLE, H5::DataSpace(1, &width), space);
    return row;
}

class H5Reader final : public LegacyReader {
    H5::H5File file;
    std::optional<H5::DataSet> trajectory, energy;
public:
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

    Frame load_frame(std::size_t i) const override
    {
        const auto width = 11*constants.size();
        return decode(slice(*trajectory, i*width, width),
                      energy ? slice(*energy, i*6, 6) : Row{});
    }
};

void attribute(H5::DataSet& data, const char* name, const std::string& value)
{
    H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
    auto attr = data.createAttribute(name, type, H5::DataSpace(H5S_SCALAR));
    attr.write(type, value);
}

class H5Writer final : public LegacyWriter {
    H5::H5File file;
    LegacyOptions options;
    HDF5Handler headers;
    int saved = 0;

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
    H5Writer(const std::string& path, std::size_t n, LegacyOptions opts)
        : LegacyWriter(Format::hdf5, n), file(path, H5F_ACC_EXCL), options(std::move(opts)) {}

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

    void flush() override { file.flush(H5F_SCOPE_GLOBAL); }
};
#endif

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
