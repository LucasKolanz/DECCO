/**
 * @file v2_hdf5.cpp
 * @brief Stores typed v2 arrays and advances the visible frame count after writing all fields.
 * @ingroup decco_data
 */

#ifdef HDF5_ENABLE
#include "resume.hpp"
#include "v2_hdf5.hpp"
#include <H5Cpp.h>
#include <algorithm>
#include <limits>
#include <map>

namespace decco::io {
namespace {
using Type = H5::PredType;
using Shape = std::vector<hsize_t>;
constexpr const char* energy_names[] = {
    "/energy/potential", "/energy/kinetic", "/energy/total",
    "/energy/momentum_magnitude", "/energy/angular_momentum_magnitude"
};

void require(bool ok, const std::string& message)
{
    if (!ok) throw std::runtime_error(message);
}

void check_count(Step n)
{
    require(n && n <= std::numeric_limits<std::size_t>::max()/3,
            "Invalid particle count");
}

void check_type(const H5::DataSet& data, const Type& type, const std::string& path)
{
    require(H5Tequal(data.getDataType().getId(), type.getId()) > 0,
            "Wrong dataset type: " + path);
}

void scalar(H5::H5File& file, const char* name, Step value)
{
    auto data = file.createDataSet(name, Type::STD_U64LE, H5::DataSpace(H5S_SCALAR));
    data.write(&value, Type::NATIVE_UINT64);
}

Step read_scalar(const H5::H5File& file, const char* name)
{
    auto data = file.openDataSet(name);
    check_type(data, Type::STD_U64LE, name);
    require(data.getSpace().getSimpleExtentType() == H5S_SCALAR, "Expected scalar");
    Step value;
    data.read(&value, Type::NATIVE_UINT64);
    return value;
}

// Keep handles open across frames. The first dimension of each time-dependent
// dataset counts saves, independent of the integration step.
class Tables {
public:
    H5::H5File file;
private:
    std::map<std::string, H5::DataSet> datasets;
    std::size_t capacity;

    void add(const char* path, const Type& type, Shape shape, bool series, bool create)
    {
        if (create) {
            auto limit = shape;
            H5::DSetCreatPropList props;
            if (series) {
                shape[0] = capacity;
                limit[0] = capacity ? capacity : H5S_UNLIMITED;
                auto chunk = shape;
                chunk[0] = chunk.size() == 1 ? 256 : 1;
                if (capacity) chunk[0] = std::min<hsize_t>(chunk[0], capacity);
                if (chunk.size() > 1) chunk[1] = std::min<hsize_t>(chunk[1], 4096);
                props.setChunk(int(chunk.size()), chunk.data());
            }
            H5::DataSpace space(int(shape.size()), shape.data(), limit.data());
            datasets.emplace(path, file.createDataSet(path, type, space, props));
        } else {
            auto data = file.openDataSet(path);
            check_type(data, type, path);
            auto space = data.getSpace();
            require(space.getSimpleExtentNdims() == int(shape.size()),
                    std::string("Wrong rank: ") + path);
            Shape actual(shape.size());
            space.getSimpleExtentDims(actual.data());
            if (series) {
                require(actual[0] >= count, std::string("Missing saved rows: ") + path);
                shape[0] = actual[0];
            }
            require(actual == shape, std::string("Wrong dimensions: ") + path);
            datasets.emplace(path, data);
        }
    }

    void setup(bool create)
    {
        add("/particles/particle_id", Type::STD_U64LE, {n}, false, create);
        for (auto path : {"/particles/radius", "/particles/mass", "/particles/moment_of_inertia"})
            add(path, Type::IEEE_F64LE, {n}, false, create);
        add("/trajectory/step", Type::STD_U64LE, {0}, true, create);
        add("/trajectory/time", Type::IEEE_F64LE, {0}, true, create);
        add("/trajectory/group_id", Type::STD_I32LE, {0,n}, true, create);
        for (auto path : {"/trajectory/position", "/trajectory/velocity",
                          "/trajectory/angular_velocity"})
            add(path, Type::IEEE_F64LE, {0,n,3}, true, create);
        add("/energy/present", Type::STD_U8LE, {0}, true, create);
        for (auto path : energy_names) add(path, Type::IEEE_F64LE, {0}, true, create);
    }

public:
    std::size_t n, count = 0;

    Tables(const std::string& path, std::size_t particles, std::size_t cap)
        : file(path, H5F_ACC_EXCL), capacity(cap), n(particles)
    {
        file.createGroup("/particles");
        file.createGroup("/trajectory");
        file.createGroup("/energy");
        scalar(file, "/schema_version", 2);
        scalar(file, "/particle_count", n);
        scalar(file, "/frame_count", 0);
        setup(true);
    }

    explicit Tables(const std::string& path, bool writable = false, std::size_t prefix = 0)
        : file(path, writable ? H5F_ACC_RDWR : H5F_ACC_RDONLY), capacity(0)
    {
        require(read_scalar(file, "/schema_version") == 2, "Expected DECCO HDF5 v2");
        auto particles = read_scalar(file, "/particle_count");
        check_count(particles);
        n = particles;
        auto saved = read_scalar(file, "/frame_count");
        require(saved <= std::numeric_limits<std::size_t>::max(), "Invalid frame count");
        require(prefix <= saved, "HDF5 output predates checkpoint");
        count = prefix ? prefix : saved;
        setup(false);
        if (writable) {
            hsize_t size, limit;
            datasets.at("/trajectory/step").getSpace().getSimpleExtentDims(&size, &limit);
            if (limit != H5S_UNLIMITED) capacity = size;
        }
    }

    const H5::DataSet& operator[](const char* name) const { return datasets.at(name); }

    // Select one complete save, including all particles and vector components.
    static H5::DataSpace select(const H5::DataSet& data, hsize_t index, hsize_t width)
    {
        auto space = data.getSpace();
        Shape size(space.getSimpleExtentNdims()), start(size.size(), 0);
        space.getSimpleExtentDims(size.data());
        size[0] = 1;
        start[0] = index;
        space.selectHyperslab(H5S_SELECT_SET, size.data(), start.data());
        require(hsize_t(space.getSelectNpoints()) == width, "Invalid frame width");
        return space;
    }

    void put(const char* name, const Type& type, const void* values, hsize_t width = 1)
    {
        auto& data = datasets.at(name);
        if (!capacity) {
            auto space = data.getSpace();
            Shape dims(space.getSimpleExtentNdims());
            space.getSimpleExtentDims(dims.data());
            dims[0] = count + 1;
            data.extend(dims.data());
        }
        data.write(values, type, H5::DataSpace(1, &width), select(data, count, width));
    }

    void get(const char* name, std::size_t index, const Type& type, void* values,
             hsize_t width = 1) const
    {
        const auto& data = datasets.at(name);
        data.read(values, type, H5::DataSpace(1, &width), select(data, index, width));
    }

    void check_capacity() const
    {
        if (capacity && count >= capacity) throw std::length_error("HDF5 capacity exhausted");
    }
};

class HdfWriter final : public Writer {
    Tables tables;
    void store_constants(const Constants& rows) override
    {
        std::vector<Step> ids;
        std::vector<double> radius, mass, inertia;
        for (const auto& c : rows) {
            ids.push_back(c.particle_id);
            radius.push_back(c.radius);
            mass.push_back(c.mass);
            inertia.push_back(c.moment_of_inertia);
        }
        tables["/particles/particle_id"].write(ids.data(), Type::NATIVE_UINT64);
        tables["/particles/radius"].write(radius.data(), Type::NATIVE_DOUBLE);
        tables["/particles/mass"].write(mass.data(), Type::NATIVE_DOUBLE);
        tables["/particles/moment_of_inertia"].write(inertia.data(), Type::NATIVE_DOUBLE);
    }

    void store_frame(const Frame& frame) override
    {
        tables.check_capacity();
        tables.put("/trajectory/step", Type::NATIVE_UINT64, &*frame.step);
        tables.put("/trajectory/time", Type::NATIVE_DOUBLE, &*frame.time);
        std::vector<int> groups;
        for (const auto& p : frame.particles) groups.push_back(p.group_id);
        tables.put("/trajectory/group_id", Type::NATIVE_INT, groups.data(), groups.size());
        std::vector<double> buffer;
        buffer.reserve(3*tables.n);
        auto vectors = [&](const char* name, Vector3 ParticleState::*member) {
            buffer.clear();
            for (const auto& p : frame.particles) {
                const auto& v = p.*member;
                buffer.insert(buffer.end(), v.begin(), v.end());
            }
            tables.put(name, Type::NATIVE_DOUBLE, buffer.data(), buffer.size());
        };
        vectors("/trajectory/position", &ParticleState::position);
        vectors("/trajectory/velocity", &ParticleState::velocity);
        vectors("/trajectory/angular_velocity", &ParticleState::angular_velocity);
        const unsigned char present = frame.energy.has_value();
        tables.put("/energy/present", Type::NATIVE_UCHAR, &present);
        const auto e = frame.energy.value_or(Energy{});
        const double values[] = {e.potential, e.kinetic, e.total, e.momentum_magnitude,
                                 e.angular_momentum_magnitude};
        for (int i = 0; i < 5; ++i)
            tables.put(energy_names[i], Type::NATIVE_DOUBLE, &values[i]);
        // Readers use this count to skip reserved rows until every field has been written.
        const Step next = tables.count + 1;
        tables.file.openDataSet("/frame_count").write(&next, Type::NATIVE_UINT64);
        ++tables.count;
    }
public:
    HdfWriter(const std::string& path, std::size_t n, std::size_t cap)
        : Writer({Format::hdf5, Schema::v2, n}), tables(path, n, cap) {}
    HdfWriter(const std::string& path, std::size_t n, const Boundary& b)
        : Writer({Format::hdf5, Schema::v2, n}, b.step, b.frames), tables(path, true, b.frames)
    {
        tables.count = b.frames;
        const Step committed = b.frames;
        tables.file.openDataSet("/frame_count").write(&committed, Type::NATIVE_UINT64);
        flush();
    }
    std::string output_path() const override { return tables.file.getFileName(); }
    void flush() override { tables.file.flush(H5F_SCOPE_GLOBAL); }
};

class HdfReader final : public Reader {
    Tables tables;
    Constants constants;
    Constants load_constants() const override { return constants; }

    Frame load_frame(std::size_t index) const override
    {
        Step step;
        double time;
        tables.get("/trajectory/step", index, Type::NATIVE_UINT64, &step);
        tables.get("/trajectory/time", index, Type::NATIVE_DOUBLE, &time);
        Frame frame{step, time, {}, std::nullopt};
        std::vector<int> groups(tables.n);
        tables.get("/trajectory/group_id", index, Type::NATIVE_INT, groups.data(), groups.size());
        for (std::size_t i = 0; i < tables.n; ++i)
            frame.particles.push_back({i, groups[i], {}, {}, {}});
        std::vector<double> buffer(3*tables.n);
        auto vectors = [&](const char* name, Vector3 ParticleState::*member) {
            tables.get(name, index, Type::NATIVE_DOUBLE, buffer.data(), buffer.size());
            for (std::size_t i = 0; i < tables.n; ++i)
                std::copy_n(buffer.data()+3*i, 3, (frame.particles[i].*member).begin());
        };
        vectors("/trajectory/position", &ParticleState::position);
        vectors("/trajectory/velocity", &ParticleState::velocity);
        vectors("/trajectory/angular_velocity", &ParticleState::angular_velocity);
        unsigned char present;
        tables.get("/energy/present", index, Type::NATIVE_UCHAR, &present);
        require(present <= 1, "Invalid energy presence flag");
        if (present) {
            double v[5];
            for (int i = 0; i < 5; ++i)
                tables.get(energy_names[i], index, Type::NATIVE_DOUBLE, &v[i]);
            frame.energy = Energy{v[0], v[1], v[2], v[3], v[4]};
        }
        return frame;
    }

public:
    explicit HdfReader(const std::string& path, std::size_t prefix = 0) : tables(path, false, prefix)
    {
        const auto n = tables.n;
        std::vector<Step> ids(n);
        std::vector<double> radius(n), mass(n), inertia(n);
        tables["/particles/particle_id"].read(ids.data(), Type::NATIVE_UINT64);
        tables["/particles/radius"].read(radius.data(), Type::NATIVE_DOUBLE);
        tables["/particles/mass"].read(mass.data(), Type::NATIVE_DOUBLE);
        tables["/particles/moment_of_inertia"].read(inertia.data(), Type::NATIVE_DOUBLE);
        for (std::size_t i = 0; i < n; ++i) {
            require(ids[i] == i, "Unexpected HDF5 particle ID");
            constants.push_back({i, radius[i], mass[i], inertia[i]});
        }
        // Validate only the committed part of the step axis, in bounded blocks.
        std::vector<Step> steps(std::min<std::size_t>(4096, tables.count));
        Step last = 0;
        const auto& data = tables["/trajectory/step"];
        for (hsize_t start = 0; start < tables.count;) {
            const hsize_t len = std::min<hsize_t>(steps.size(), tables.count-start);
            auto space = data.getSpace();
            space.selectHyperslab(H5S_SELECT_SET, &len, &start);
            data.read(steps.data(), Type::NATIVE_UINT64, H5::DataSpace(1, &len), space);
            for (hsize_t i = 0; i < len; ++i) {
                require(start+i == 0 || steps[i] > last, "Non-increasing saved steps");
                last = steps[i];
            }
            start += len;
        }
    }
    Layout layout() const override { return {Format::hdf5, Schema::v2, tables.n}; }
    std::size_t frame_count() const override { return tables.count; }
};
} // namespace

std::unique_ptr<Writer> resume_hdf5(const std::string& path, const Boundary& b,
                                    const Constants& constants, const Frame& frame)
{
    verify_boundary(HdfReader(path, b.frames), b, constants, frame);
    return std::make_unique<HdfWriter>(path, constants.size(), b);
}

std::unique_ptr<Reader> open_v2_hdf5(const std::string& path)
{
    return std::make_unique<HdfReader>(path);
}

std::unique_ptr<Writer> create_v2_hdf5(const std::string& path, std::size_t n, std::size_t cap)
{
    check_count(n);
    if (cap == H5S_UNLIMITED) throw std::invalid_argument("Use zero for extensible HDF5");
    return std::make_unique<HdfWriter>(path, n, cap);
}
} // namespace decco::io
#endif
