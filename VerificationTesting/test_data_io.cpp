#include <cassert>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include "../data/DECCOData.hpp"

#include "../data/data_io.hpp"
#include "../data/legacy_io.hpp"
#include "../data/v2_csv.hpp"
#ifdef HDF5_ENABLE
#include "../data/v2_hdf5.hpp"
#endif

namespace contract {
using namespace decco::io;

// Exercise the shared rules without depending on a file adapter.
struct MemoryReader : Reader {
    Layout info;
    Constants constants;
    std::vector<Frame> frames;
    explicit MemoryReader(Layout layout) : info(layout) {}
    Layout layout() const override { return info; }
    std::size_t frame_count() const override { return frames.size(); }
    Constants load_constants() const override { return constants; }
    Frame load_frame(std::size_t i) const override { return frames.at(i); }
};

struct MemoryWriter : Writer {
    MemoryReader& output;
    explicit MemoryWriter(MemoryReader& r) : Writer(r.info), output(r) {}
    MemoryWriter(MemoryReader& r, Step step) : Writer(r.info, step), output(r) {}
    void store_constants(const Constants& rows) override { output.constants = rows; }
    void store_frame(const Frame& frame) override { output.frames.push_back(frame); }
    void flush() override {}
};

template<class Error, class Action>
void rejects(Action action)
{
    try { action(); }
    catch (const Error&) { return; }
    assert(false && "Expected exception");
}

void check(Format format)
{
    MemoryReader reader({format, Schema::v2, 2});
    MemoryWriter writer(reader);
    Constants constants{{0,1,2,3}, {1,4,5,6}};
    Frame frame{0, 0.0, {{0,3,{1,2,3},{4,5,6},{7,8,9}},
                         {1,4,{},{},{}}}, Energy{1,2,3,4,5}};
    rejects<std::out_of_range>([&]{ reader.read_last_frame(); });
    rejects<std::logic_error>([&]{ writer.append_frame(frame); });
    rejects<std::invalid_argument>([&]{ writer.write_constants({constants[0]}); });
    writer.write_constants(constants);
    rejects<std::logic_error>([&]{ writer.write_constants(constants); });
    assert(reader.read_constants()[1].mass == 5);
    writer.append_frame(frame);
    rejects<std::invalid_argument>([&]{ writer.append_frame(frame); });
    frame.step.reset();
    rejects<std::invalid_argument>([&]{ writer.append_frame(frame); });
    frame.step = Step{1} << 34;
    frame.time.reset();
    rejects<std::invalid_argument>([&]{ writer.append_frame(frame); });
    frame.time = 0.125;
    frame.particles[1].particle_id = 0;
    rejects<std::invalid_argument>([&]{ writer.append_frame(frame); });
    frame.particles[1].particle_id = 1;
    writer.append_frame(frame);
    writer.flush();
    assert(reader.frame_count() == 2);
    assert(reader.read_frame(0).step == 0);
    assert(reader.read_frame(1).step == frame.step);
    assert(reader.read_last_frame().energy->total == 3);
    rejects<std::out_of_range>([&]{ reader.read_frame(2); });
    MemoryWriter resumed(reader, *frame.step);
    rejects<std::invalid_argument>([&]{ resumed.append_frame(frame); });
    ++*frame.step;
    frame.time = 0.25;
    resumed.append_frame(frame);
    assert(reader.read_last_frame().step == frame.step);

    MemoryReader legacy({format, Schema::legacy, 2});
    MemoryWriter old(legacy);
    old.write_constants(constants);
    frame.step.reset();
    frame.time.reset();
    frame.energy.reset();
    old.append_frame(frame);
    assert(!legacy.read_last_frame().step);
    legacy.frames.back().particles.pop_back();
    rejects<std::invalid_argument>([&]{ legacy.read_last_frame(); });
}
} // namespace contract

namespace {
using Row = std::vector<double>;

std::vector<std::string> lines(const std::string& path)
{
    std::ifstream input(path);
    assert(input);
    std::vector<std::string> result;
    std::string line;
    while (std::getline(input, line)) result.push_back(line);
    return result;
}

void csv(const std::string& dir)
{
    const std::string file = "2_simData.csv";
    DECCOData data(dir + file, 2);
    assert(data.getWidth("simData") == 22);
    assert(data.getWidth("constants") == 3);
    assert(data.getWidth("energy") == 6);
    Row constants{1,2,3,4,5,6};
    Row initial(22, 0);
    Row final{1,2,3,0,3,4,5,6,7,8,9, -1,-2,-3,3,4,0,5,-6,-7,-8,10};
    Row energy{0,1,2,3,4,5, 1,2,3,5,6,7};
    assert(data.Write(constants, "constants"));
    assert(data.Write(initial, "simData"));
    assert(data.Write(final, "simData"));
    assert(data.Write(energy, "energy"));

    const auto rows = lines(dir + file);
    assert(rows.size() == 3);
    assert(data.genMetaData(0) == rows[0] + "\n");
    assert(data.genMetaData(1) == "Time,PE,KE,E,p,L\n");
    assert(rows[0] == "x0,y0,z0,wx0,wy0,wz0,wmag0,vx0,vy0,vz0,bound0,"
                      "x1,y1,z1,wx1,wy1,wz1,wmag1,vx1,vy1,vz1,bound1");
    assert(rows[1] == "0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0");
    assert(rows[2] == "1,2,3,0,3,4,5,6,7,8,9,-1,-2,-3,3,4,0,5,-6,-7,-8,10");
    assert(lines(dir + "2_constants.csv") == std::vector<std::string>({"1,2,3","4,5,6"}));
    assert(lines(dir + "2_energy.csv") == std::vector<std::string>(
        {"Time,PE,KE,E,p,L","0,1,2,3,4,5","1,2,3,5,6,7"}));

    assert(CSVHandler::get_num_particles(dir, file) == 2);
    assert(CSVHandler::get_num_groups(dir, file) == 2);
    double radius[2], mass[2], inertia[2];
    CSVHandler::loadConsts(dir, file, radius, mass, inertia);
    vec3 pos[2], spin[2], vel[2];
    int group[2];
    CSVHandler::loadCSVSimData(dir, file, pos, spin, vel, group);
    for (int i = 0; i < 2; ++i) {
        assert(radius[i] == constants[3*i]);
        assert(mass[i] == constants[3*i+1]);
        assert(inertia[i] == constants[3*i+2]);
        assert(group[i] == final[11*i+10]);
        for (int k = 0; k < 3; ++k) {
            assert(pos[i][k] == final[11*i+k]);
            assert(spin[i][k] == final[11*i+3+k]);
            assert(vel[i][k] == final[11*i+7+k]);
        }
    }

    DECCOData relax(dir + "2_RELAXsimData.csv", 2);
    assert(relax.Write(initial, "simData"));
    std::ofstream(dir + "notes_simData.csv") << "unrelated file\n";
    std::ofstream(dir + "999999999999999999999_simData.csv") << "out of range\n";
    assert(find_file_name(dir, 2) == dir + file);
    assert(find_file_name(dir, 2, true) == dir + "2_RELAXsimData.csv");
    assert(data.writeCheckpoint());
    assert(lines(dir + "2_checkpoint.txt").empty());
}

#ifdef HDF5_ENABLE
void hdf5(const std::string& path, int capacity)
{
    DECCOData data(path, 1, capacity);
    Row constants{1,2,3};
    assert(data.Write(constants, "constants"));
    Row first{1,2,3,0,3,4,5,6,7,8,9};
    Row second{-1,-2,-3,3,4,0,5,-6,-7,-8,10};
    assert(data.Write(first, "simData"));
    assert(data.Write(second, "simData"));
    Row both = first;
    both.insert(both.end(), second.begin(), second.end());
    assert(data.Read("simData") == both);
    assert(data.Read("simData", false, 0) == first);
    assert(data.Read("simData", false, 1) == second);
    assert(data.ReadMetaData("simData") == data.genMetaData(0));
}
#endif
}

namespace legacy_tests {
using namespace decco::io;
using contract::rejects;

void round_trip(const std::string& path, Format format, LegacyOptions options = {})
{
    auto writer = create_legacy(path, 2, options);
    writer->write_constants({{0,1,2,3}, {1,4,5,6}});
    Frame frame{0, 0.0, {{0,7,{1,2,3},{4,5,6},{0,3,4}},
                         {1,8,{-1,-2,-3},{-4,-5,-6},{0,0,0}}},
                Energy{1,2,3,4,5}};
    writer->append_frame(frame);
    frame.step = 123;
    frame.time = 0.125;
    frame.particles[1].position[0] = 1.2345678901234567;
    frame.energy->potential = -5;
    frame.energy->total = -3;
    writer->append_frame(frame);
    frame.step = 124;
    frame.energy.reset();
    rejects<std::invalid_argument>([&]{ writer->append_frame(frame); });
    writer->flush();
    writer.reset();

    auto reader = open_legacy(path);
    assert(reader->layout().format == format);
    assert(reader->layout().schema == Schema::legacy);
    assert(reader->layout().particle_count == 2);
    assert(reader->read_constants()[1].moment_of_inertia == 6);
    assert(reader->frame_count() == 2);
    const auto last = reader->read_last_frame();
    assert(!last.step && last.time == 0.125);
    assert(last.energy && last.energy->total == -3);
    assert(last.energy->angular_momentum_magnitude == 5);
    assert(last.particles[1].position == frame.particles[1].position);
    assert(last.particles[1].velocity == frame.particles[1].velocity);
    assert(last.particles[0].angular_velocity == frame.particles[0].angular_velocity);
    assert(last.particles[1].group_id == 8);
    assert(reader->read_frame(0).particles[1].position[0] == -1);
    rejects<std::out_of_range>([&]{ reader->read_frame(2); });
    rejects<std::runtime_error>([&]{ create_legacy(path, 2); });
}

void check_csv(const std::string& dir)
{
    // Written by the original DECCOData fixture above.
    auto old = open_legacy(dir + "2_simData.csv");
    assert(old->frame_count() == 2);
    assert(old->read_last_frame().particles[1].velocity[2] == -8);
    assert(old->read_frame(0).time == 0);
    const std::string name = "2_RELAXsimData.csv";
    const std::string path = dir + "legacy_" + name;
    round_trip(path, Format::csv);
    vec3 pos[2], spin[2], vel[2];
    int group[2];
    CSVHandler::loadCSVSimData(dir, "legacy_" + name, pos, spin, vel, group);
    assert(group[1] == 8 && spin[0].z == 4 && vel[1].y == -5);
    assert(lines(path)[1].find("1,2,3,0,3,4,5,4,5,6,7,") == 0);

    const auto bare = dir + "1_simData.csv";
    auto writer = create_legacy(bare, 1);
    writer->write_constants({{0,1,2,3}});
    Frame frame{};
    frame.particles.push_back({0,0,{},{},{}});
    writer->append_frame(frame);
    writer.reset();
    auto last = open_legacy(bare)->read_last_frame();
    assert(!last.step && !last.time && !last.energy);
    std::ofstream(bare, std::ios::app) << "1,2,3\n";
    rejects<std::runtime_error>([&]{ open_legacy(bare); });
    rejects<std::invalid_argument>([&]{ create_legacy(bare, 0); });
}

#ifdef HDF5_ENABLE
void check_hdf5(const std::string& dir)
{
    for (const auto& name : {"1_data.h5", "1_RELAXdata.h5"}) {
        auto old = open_legacy(dir + name);
        assert(old->frame_count() == 2);
        assert(old->read_last_frame().particles[0].group_id == 10);
        assert(!old->read_last_frame().energy);
    }
    for (std::size_t capacity : {0, 4}) {
        const auto path = dir + (capacity ? "2_data.h5" : "2_RELAXdata.h5");
        round_trip(path, Format::hdf5, {capacity, "legacy metadata"});
        DECCOData original(path, 2);
        auto first = original.Read("simData", false, 0);
        assert(first.size() == 22 && first[6] == 5 && first[10] == 7);
        assert(original.Read("energy", false, 1)[0] == 0.125);
        assert(original.Read("constants")[5] == 6);
        assert(HDF5Handler::readMetadataFromDataset("constants", path, "sim_info")
               == "legacy metadata");
        H5::H5File file(path, H5F_ACC_RDONLY);
        assert(file.openDataSet("simData").getSpace().getSimpleExtentNpoints()
               == (capacity ? 88 : 44));
    }
    const auto path = dir + "fixed.h5";
    auto writer = create_legacy(path, 1, {1, {}});
    writer->write_constants({{0,1,2,3}});
    Frame frame{};
    frame.particles.push_back({0,0,{},{},{}});
    writer->append_frame(frame);
    rejects<std::length_error>([&]{ writer->append_frame(frame); });
    writer.reset();
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        int bad = 2;
        file.openDataSet("writes").write(&bad, H5::PredType::NATIVE_INT);
    }
    rejects<std::runtime_error>([&]{ open_legacy(path); });
}
#endif
} // namespace legacy_tests

namespace v2_tests {
using namespace decco::io;
using contract::rejects;

void check(const std::string& dir)
{
    const auto base = dir + "v2_2_";
    const auto path = base + "trajectory.csv";
    const auto energy = base + "energy.csv";
    const auto particles = base + "particles.csv";
    auto writer = create_v2_csv(path, 2);
    Constants constants{{0,1,2,3}, {1,4,5,6}};
    writer->write_constants(constants);
    writer->flush();
    assert(open_v2_csv(path)->frame_count() == 0);
    Frame f{0, 0., {{0,3,{1,2,3},{4,5,6},{7,8,9}},
                     {1,-1,{-1,-2,-3},{},{}}}, std::nullopt};
    writer->append_frame(f);
    f.step = (Step{1} << 53) + 1;
    f.time = 0.125;
    f.energy = Energy{-2,3,1,4,5};
    f.particles[1].position[0] = 1.2345678901234567e-12;
    writer->append_frame(f);
    writer->flush();
    writer.reset();

    auto rows = lines(path);
    assert(rows.size() == 5);
    assert(rows[0] == "step,time,particle_id,group_id,x,y,z,vx,vy,vz,wx,wy,wz");
    assert(rows[1] == "0,0,0,3,1,2,3,4,5,6,7,8,9");
    assert(rows[2] == "0,0,1,-1,-1,-2,-3,0,0,0,0,0,0");
    assert(lines(particles) == std::vector<std::string>({
        "particle_id,radius,mass,moment_of_inertia","0,1,2,3","1,4,5,6"}));
    const auto energies = lines(energy);
    assert(energies.size() == 2);
    assert(energies[1] == "9007199254740993,0.125,-2,3,1,4,5");
    auto reader = open_v2_csv(path);
    assert(reader->layout().schema == Schema::v2);
    assert(reader->layout().particle_count == 2);
    assert(reader->read_constants()[1].mass == 5);
    assert(reader->frame_count() == 2);
    auto last = reader->read_last_frame();
    assert(last.step == f.step && last.time == f.time);
    assert(last.energy && last.energy->potential == -2);
    assert(last.particles[1].position == f.particles[1].position);
    assert(last.particles[0].angular_velocity == f.particles[0].angular_velocity);
    assert(!reader->read_frame(0).energy);
    assert(reader->read_frame(0).particles[1].group_id == -1);
    rejects<std::runtime_error>([&]{ create_v2_csv(path, 2); });
    rejects<std::invalid_argument>([&]{ create_v2_csv(dir + "2_simData.csv", 2); });

    std::ofstream(energy, std::ios::app) << energies[1] << '\n';
    rejects<std::runtime_error>([&]{ open_v2_csv(path); });
    std::ofstream(energy) << energies[0] << "\n0,1,-2,3,1,4,5\n";
    rejects<std::runtime_error>([&]{ open_v2_csv(path); });
    std::ofstream(energy) << energies[0] << '\n';
    auto bad = [&](const std::string& body) {
        std::ofstream(path) << rows[0] << '\n' << body;
        rejects<std::runtime_error>([&]{ open_v2_csv(path); });
    };
    bad(rows[1]);
    bad(rows[1] + "\n" + rows[1]);
    bad(rows[1] + "\n" + rows[4]);
    bad(rows[1] + ",0\n" + rows[2]);
    bad(rows[3] + "\n" + rows[4] + "\n" + rows[1] + "\n" + rows[2]);
    std::ofstream(path) << rows[0] << "\r\n" << rows[1] << "\r\n" << rows[2];
    assert(open_v2_csv(path)->frame_count() == 1);
    std::ofstream(dir + "9_energy.csv") << "Time,PE,KE,E,p,L\n";
    rejects<std::runtime_error>([&]{ create_v2_csv(dir + "9_trajectory.csv", 9); });
    assert(lines(dir + "9_energy.csv")[0] == "Time,PE,KE,E,p,L");
}
} // namespace v2_tests

#ifdef HDF5_ENABLE
namespace hdf_v2_tests {
using namespace decco::io;
using contract::rejects;

void check(const std::string& dir, std::size_t capacity)
{
    const auto base = dir + (capacity ? "fixed_v2_2_" : "extend_v2_2_");
    const auto path = base + "data.h5";
    const auto csv = base + "trajectory.csv";
    const Constants constants{{0,1,2,3},{1,4,5,6}};
    Frame frame{0,0.,{{0,-1,{1,2,3},{4,5,6},{7,8,9}},
                      {1,7,{-1,-2,-3},{-4,-5,-6},{-7,-8,-9}}}, std::nullopt};
    {
        auto h = create_v2_hdf5(path, 2, capacity);
        auto c = create_v2_csv(csv, 2);
        for (Writer* writer : {h.get(), c.get()}) {
            writer->write_constants(constants);
            writer->append_frame(frame);
        }
        frame.step = (Step{1} << 53) + 1;
        frame.time = 0.125;
        frame.particles[0].group_id = 11;
        frame.particles[1].position[0] = 1.2345678901234567e-12;
        frame.energy = Energy{-2,3,1,4,5};
        for (Writer* writer : {h.get(), c.get()}) {
            writer->append_frame(frame);
            rejects<std::invalid_argument>([&]{ writer->append_frame(frame); });
            writer->flush();
        }
    }
    {
        H5::H5File file(path, H5F_ACC_RDONLY);
        auto space = file.openDataSet("/trajectory/position").getSpace();
        assert(space.getSimpleExtentNdims() == 3);
        hsize_t dims[3], limit[3];
        space.getSimpleExtentDims(dims, limit);
        assert(dims[0] == (capacity ? capacity : 2) && dims[1] == 2 && dims[2] == 3);
        assert(limit[0] == (capacity ? capacity : H5S_UNLIMITED));
        assert(file.openDataSet("/particles/mass").getSpace().getSimpleExtentNpoints() == 2);
        auto h = open_v2_hdf5(path);
        auto c = open_v2_csv(csv);
        assert(h->layout().schema == Schema::v2 && h->layout().format == Format::hdf5);
        assert(h->frame_count() == 2 && h->layout().particle_count == 2);
        assert(h->read_constants()[1].moment_of_inertia == 6);
        assert(!h->read_frame(0).energy);
        assert(h->read_last_frame().step == frame.step);
        rejects<std::out_of_range>([&]{ h->read_frame(2); });
        for (std::size_t i = 0; i < 2; ++i) {
            const auto a = h->read_frame(i);
            const auto b = c->read_frame(i);
            assert(a.step == b.step && a.time == b.time);
            for (std::size_t j = 0; j < 2; ++j) {
                const auto& p = a.particles[j];
                const auto& q = b.particles[j];
                assert(p.particle_id == j && p.group_id == q.group_id);
                assert(p.position == q.position && p.velocity == q.velocity);
                assert(p.angular_velocity == q.angular_velocity);
            }
        }
        const auto e = h->read_last_frame().energy;
        assert(e && e->potential == -2 && e->kinetic == 3 && e->total == 1);
        assert(e->momentum_magnitude == 4 && e->angular_momentum_magnitude == 5);
    }
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        Step bad = 99;
        file.openDataSet(capacity ? "/frame_count" : "/schema_version")
            .write(&bad, H5::PredType::NATIVE_UINT64);
    }
    rejects<std::runtime_error>([&]{ open_v2_hdf5(path); });
}

void limits(const std::string& dir)
{
    const auto path = dir + "capacity_v2.h5";
    rejects<std::runtime_error>([&]{ create_v2_hdf5(path, 0); });
    auto writer = create_v2_hdf5(path, 1, 1);
    writer->write_constants({{0,1,2,3}});
    Frame f{0,0.,{{0,0,{},{},{}}},std::nullopt};
    writer->append_frame(f);
    f.step = 1;
    rejects<std::length_error>([&]{ writer->append_frame(f); });
    writer.reset();
    assert(open_v2_hdf5(path)->frame_count() == 1);
}
} // namespace hdf_v2_tests
#endif

namespace {
void check_dispatch(const std::string& dir, decco::io::Format format)
{
    using namespace decco::io;
    for (auto schema : {Schema::legacy, Schema::v2}) {
        const Layout layout{format, schema, 2};
        const auto name = trajectory_name(layout, true);
        assert(name == (format == Format::hdf5 ? "2_RELAXdata.h5" :
                        schema == Schema::legacy ? "2_RELAXsimData.csv" : "2_RELAXtrajectory.csv"));
        const auto path = dir + (schema == Schema::v2 ? "new_" : "old_") + name;
        auto writer = create_trajectory(path,layout);
        writer->write_constants({{0,1,2,3},{1,4,5,6}});
        writer->append_frame({7,0.5,{{0,0,{},{},{}},{1,1,{1,2,3},{4,5,6},{7,8,9}}},
                              Energy{1,2,3,4,5}});
        writer->flush();
        writer.reset();
        assert(detect_schema(path) == schema);
        auto reader = open_trajectory(path);
        assert(reader->layout().format == format && reader->layout().schema == schema);
        assert(reader->read_constants()[1].mass == 5);
        const auto frame = reader->read_last_frame();
        assert(frame.step.has_value() == (schema == Schema::v2));
        if (frame.step) assert(*frame.step == 7);
        assert(frame.time == 0.5 && frame.energy && frame.energy->total == 3);
        const auto& p = frame.particles.at(1);
        assert(p.group_id == 1 && p.position[0] == 1);
        assert(p.velocity[0] == 4 && p.angular_velocity[0] == 7);
    }
}
}

int main(int argc, char** argv)
{
    assert(argc == 2);
    const std::string dir = std::string(argv[1]) + "/";
    using namespace decco::io;
    std::ofstream(dir + "input.json") << R"({"dataFormat":"csv"})";
    assert(find_restart_point(dir, 42) == dir + "42_simData.csv");
    assert(find_restart_point(dir, 42, true) == dir + "42_RELAXsimData.csv");
#ifdef HDF5_ENABLE
    std::ofstream(dir + "input.json") << R"({"dataFormat":"h5"})";
    assert(find_restart_point(dir, 42) == dir + "42_data.h5");
    std::ofstream(dir + "input.json") << R"({"dataFormat":"hdf5"})";
    assert(find_restart_point(dir, 42, true) == dir + "42_RELAXdata.h5");
#endif
    std::remove((dir + "input.json").c_str());
    check_dispatch(dir, Format::csv);
    contract::rejects<std::invalid_argument>([&]{ open_trajectory(dir+"2_energy.csv"); });
    contract::rejects<std::invalid_argument>([&]{
        create_trajectory(dir+"bad_trajectory.csv",{Format::hdf5,Schema::v2,2});
    });
    contract::check(decco::io::Format::csv);
    csv(dir);
    legacy_tests::check_csv(dir);
    v2_tests::check(dir);
    std::cout << "CSV v2 checks passed\n";
    std::cout << "Legacy CSV and discovery checks passed\n";
#ifdef HDF5_ENABLE
    check_dispatch(dir, Format::hdf5);
    contract::check(decco::io::Format::hdf5);
    hdf5(dir + "1_data.h5", 2);
    hdf5(dir + "1_RELAXdata.h5", -1);
    legacy_tests::check_hdf5(dir);
    hdf_v2_tests::check(dir, 0);
    hdf_v2_tests::check(dir, 4);
    hdf_v2_tests::limits(dir);
    std::cout << "HDF5 v2 checks passed\n";
    std::cout << "Fixed and extensible HDF5 checks passed\n";
#else
    contract::rejects<std::runtime_error>([&]{ open_trajectory(dir+"missing.h5"); });
    contract::rejects<std::runtime_error>([&]{ decco::io::open_legacy(dir + "missing.h5"); });
    contract::rejects<std::runtime_error>([&]{ decco::io::create_legacy(dir + "disabled.h5", 1); });
    std::cout << "HDF5 checks skipped (CSV build)\n";
#endif
}
