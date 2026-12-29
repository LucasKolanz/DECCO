/**
 * @file convert.cpp
 * @brief Converts one closed stage into a new directory. See @ref decco_formats.
 * @details The converter reads constants once and transfers one frame at a time. Timeline supplies
 * missing steps or exports them separately. A sibling staging directory keeps partial conversions
 * out of the requested destination.
 * @see @ref decco_data_guide
 * @ingroup decco_data
 */

// Convert a single saved DECCO stage using the same backends as Collider.
#include "data_io.hpp"
#ifdef HDF5_ENABLE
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

/// @brief Command syntax shared by help and argument errors.
constexpr auto usage =
    "decco_convert INPUT NEW_DIRECTORY {legacy|v2} {csv|h5} "
    "[--skip POSITIVE_INTEGER | --timeline FILE]\n"
    "For legacy to v2, supply the integration steps per save (starting at 0) "
    "or a CSV with header step,time and one row per snapshot.\n";

/// @brief Checks a stage suffix when preserving the RELAX naming convention.
bool ends_with(const std::string& name, const std::string& suffix)
{
    return name.size() >= suffix.size() &&
           name.compare(name.size()-suffix.size(), suffix.size(), suffix) == 0;
}

/**
 * @brief Parses a step or save interval as an unsigned integer.
 * @param[in] text Complete numeric field.
 * @return Parsed integer after checking that the entire field was consumed.
 */
Step number(const std::string& text)
{
    Step value{};
    const auto end = text.data()+text.size();
    auto parsed = std::from_chars(text.data(),end,value);
    if (parsed.ec != std::errc{} || parsed.ptr != end)
        throw std::invalid_argument("Invalid unsigned integer: "+text);
    return value;
}

/**
 * @brief Supplies or preserves integration clocks when crossing the legacy schema boundary.
 * @details Legacy records have no step field. A regular schedule uses the save ordinal and stride. An
 * explicit timeline also represents irregular saves and missing times.
 */
struct Timeline {
    Step skip = 0; ///< Integration steps between saves, or zero when unused.
    std::ifstream input; ///< Optional source of explicit step and time pairs.
    std::ofstream output; ///< Optional timeline accompanying a legacy export.

    /**
     * @brief Opens a timeline and checks its two-column header.
     * @param[in] path Source timeline CSV path.
     */
    void read_table(const std::string& path)
    {
        input.open(path);
        std::string header;
        if (!std::getline(input,header) || (header != "step,time" && header != "step,time\r"))
            throw std::runtime_error("Expected a timeline beginning with step,time in "+path);
    }

    /**
     * @brief Transfers timing information for one save.
     * @param[in,out] frame Snapshot whose clock is reconstructed or exported.
     * @param[in] index Zero-based ordinal for a fixed-stride reconstruction.
     * @details When exporting to legacy, preserve the clock in the companion before clearing time on
     * energy-free frames. A supplied timeline must match any existing energy time exactly.
     */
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

/**
 * @brief Converts a closed stage and publishes the destination after closing the writer.
 * @param[in] argc Number of command-line arguments including the program name.
 * @param[in] argv Input, destination, target schema and format, and optional clock settings.
 * @details The temporary directory is a sibling of the destination. On failure the converter attempts
 * to remove it before propagating the error.
 */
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
    auto reader = open_trajectory(source.string());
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
    const auto filename = trajectory_name(to,relax);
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
        auto writer = create_trajectory((temp/filename).string(),to);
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

/**
 * @brief Reports conversion failures to the command line.
 * @param[in] argc Argument count including the executable.
 * @param[in] argv Source trajectory, destination directory, schema, format and optional timeline arguments.
 * @return Process exit status.
 */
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
