// Convert a single saved DECCO stage using the same backends as Collider.
#include "legacy_io.hpp"
#include "v2_csv.hpp"
#ifdef HDF5_ENABLE
#include "v2_hdf5.hpp"
#include <H5Cpp.h>
#endif
#include <charconv>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <system_error>

namespace fs = std::filesystem;
namespace {
using namespace decco::io;

constexpr auto usage =
    "decco_convert INPUT NEW_DIRECTORY {legacy|v2} {csv|h5} "
    "[--skip POSITIVE_INTEGER | --timeline FILE]\n"
    "For legacy to v2, supply the integration steps per save (starting at 0) "
    "or a CSV with header step,time and one row per snapshot.\n";

bool ends_with(const std::string& name, const std::string& suffix)
{
    return name.size() >= suffix.size() &&
           name.compare(name.size()-suffix.size(), suffix.size(), suffix) == 0;
}

std::unique_ptr<Reader> open_input(const fs::path& path)
{
    const auto name = path.filename().string();
    if (ends_with(name,"trajectory.csv")) return open_v2_csv(path.string());
    if (ends_with(name,"simData.csv")) return open_legacy(path.string());
    if (path.extension() != ".h5" && path.extension() != ".hdf5")
        throw std::invalid_argument("Expected simData.csv, trajectory.csv or HDF5 input");
#ifdef HDF5_ENABLE
    {
        H5::H5File file(path.string(),H5F_ACC_RDONLY);
        if (H5Lexists(file.getId(),"schema_version",H5P_DEFAULT) > 0)
            return open_v2_hdf5(path.string());
    }
    return open_legacy(path.string());
#else
    throw std::runtime_error("HDF5 input requires HDF5_TEST=1");
#endif
}

std::unique_ptr<Writer> create_output(const fs::path& path, const Layout& layout)
{
    if (layout.schema == Schema::legacy)
        return create_legacy(path.string(),layout.particle_count);
    if (layout.format == Format::csv)
        return create_v2_csv(path.string(),layout.particle_count);
#ifdef HDF5_ENABLE
    return create_v2_hdf5(path.string(),layout.particle_count);
#else
    throw std::runtime_error("HDF5 output requires HDF5_TEST=1");
#endif
}

Step number(const std::string& text)
{
    Step value{};
    const auto end = text.data()+text.size();
    auto parsed = std::from_chars(text.data(),end,value);
    if (parsed.ec != std::errc{} || parsed.ptr != end)
        throw std::invalid_argument("Invalid unsigned integer: "+text);
    return value;
}

struct Timeline {
    Step skip = 0;
    std::ifstream input;
    std::ofstream output;

    void read_table(const std::string& path)
    {
        input.open(path);
        std::string header;
        if (!std::getline(input,header) || (header != "step,time" && header != "step,time\r"))
            throw std::runtime_error("Expected a timeline beginning with step,time in "+path);
    }

    void apply(Frame& frame, std::size_t index)
    {
        if (skip) {
            if (!frame.time) throw std::runtime_error("Missing legacy time. Supply --timeline");
            if (index > std::numeric_limits<Step>::max()/skip)
                throw std::overflow_error("Step overflow");
            frame.step = index*skip;
        }
        if (input.is_open()) {
            std::string line;
            if (!std::getline(input,line)) throw std::runtime_error("Timeline too short");
            const auto comma = line.find(',');
            if (comma == std::string::npos) throw std::runtime_error("Expected step,time");
            frame.step = number(line.substr(0,comma));
            std::istringstream field(line.substr(comma+1));
            double time;
            if (!(field >> time) || !(field >> std::ws).eof() || !std::isfinite(time))
                throw std::runtime_error("Invalid timeline time");
            if (frame.time && *frame.time != time)
                throw std::runtime_error("Timeline disagrees with legacy energy time");
            frame.time = time;
        }
        if (output.is_open()) {
            output << *frame.step << ',' << *frame.time << '\n';
            if (!frame.energy) frame.time.reset();
        }
    }
};

void convert(int argc, char** argv)
{
    if (argc != 5 && argc != 7) throw std::invalid_argument(usage);
    const fs::path source(argv[1]);
    fs::path dest(argv[2]);
    if (dest.filename().empty()) dest = dest.parent_path();
    const std::string schema(argv[3]), format(argv[4]);
    if ((schema != "v2" && schema != "legacy") || (format != "csv" && format != "h5"))
        throw std::invalid_argument(usage);
    if (dest.empty() || fs::exists(dest)) throw std::runtime_error("Choose a new output directory");
#ifndef HDF5_ENABLE
    if (format == "h5") throw std::runtime_error("HDF5 output requires HDF5_TEST=1");
#endif
    auto reader = open_input(source);
    const auto from = reader->layout();
    const Layout to{format == "csv" ? Format::csv : Format::hdf5,
                    schema == "v2" ? Schema::v2 : Schema::legacy,from.particle_count};
    if (!reader->frame_count()) throw std::runtime_error("No saved frames");
    Timeline clock;
    if (from.schema == Schema::legacy && to.schema == Schema::v2) {
        if (argc != 7) throw std::invalid_argument(usage);
        const std::string flag(argv[5]);
        if (flag == "--timeline") clock.read_table(argv[6]);
        else if (flag == "--skip") {
            clock.skip = number(argv[6]);
            if (!clock.skip) throw std::invalid_argument("Expected positive skip");
        } else throw std::invalid_argument(usage);
    } else if (argc != 5) throw std::invalid_argument("Timing options require legacy to v2");

    const auto name = source.filename().string();
    const bool relax = ends_with(name,"RELAXsimData.csv") || ends_with(name,"RELAXtrajectory.csv")
                    || ends_with(name,"RELAXdata.h5") || ends_with(name,"RELAXdata.hdf5");
    const auto prefix = std::to_string(from.particle_count)+(relax ? "_RELAX" : "_");
    const auto filename = prefix+(format == "h5" ? "data.h5" :
                                  (schema == "v2" ? "trajectory.csv" : "simData.csv"));
    // A sibling directory keeps incomplete stages out of the destination.
    auto temp = dest;
    temp += ".converting";
    if (!fs::create_directory(temp)) throw std::runtime_error("Staging directory exists: "+temp.string());
    try {
        if (from.schema == Schema::v2 && to.schema == Schema::legacy) {
            clock.output.exceptions(std::ios::failbit | std::ios::badbit);
            clock.output.open(temp/(prefix+"timeline.csv"));
            clock.output << std::setprecision(std::numeric_limits<double>::max_digits10)
                         << "step,time\n";
        }
        auto writer = create_output(temp/filename,to);
        writer->write_constants(reader->read_constants());
        for (std::size_t i=0; i<reader->frame_count(); ++i) {
            auto frame = reader->read_frame(i);
            clock.apply(frame,i);
            writer->append_frame(frame);
        }
        if (clock.input.is_open() && (clock.input.peek() != EOF || clock.input.bad()))
            throw std::runtime_error("Extra or unreadable timeline rows");
        if (clock.output.is_open()) clock.output.close();
        writer->flush();
        writer.reset();
        if (fs::exists(dest)) throw std::runtime_error("Output directory already exists");
        fs::rename(temp,dest);
    } catch (...) {
        std::error_code error;
        fs::remove_all(temp,error);
        throw;
    }
    std::cout << reader->frame_count() << " frames written to " << dest/filename << '\n';
}
}

int main(int argc, char** argv)
{
    if (argc == 2 && std::string(argv[1]) == "--help") {
        std::cout << usage;
        return 0;
    }
    try {
        convert(argc,argv);
        return 0;
#ifdef HDF5_ENABLE
    } catch (const H5::Exception& e) {
        std::cerr << e.getDetailMsg() << '\n';
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
    }
    return 1;
}
