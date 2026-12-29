/**
 * @file data_io.cpp
 * @brief Selects a trajectory backend by extension, CSV suffix and HDF5 schema marker.
 * @details The extension selects a storage format. The CSV suffix or HDF5 schema marker identifies
 * the record layout. Readers inspect existing output while writers use the layout supplied by the
 * caller.
 * @see @ref decco_data_guide
 * @ingroup decco_data
 */

#include "data_io.hpp"
#include "legacy_io.hpp"
#include "v2_csv.hpp"
#ifdef HDF5_ENABLE
#include "v2_hdf5.hpp"
#include <H5Cpp.h>
#endif

namespace decco::io {
namespace {
/// @brief Tests an exact, case-sensitive suffix without allocating a substring.
bool ends_with(const std::string& path, const std::string& suffix)
{
    return path.size() >= suffix.size() &&
           path.compare(path.size()-suffix.size(), suffix.size(), suffix) == 0;
}

/**
 * @brief Determines storage support before selecting a schema.
 * @param[in] path Primary trajectory path.
 * @return CSV or HDF5 according to the extension.
 * @throws std::invalid_argument For an unsupported extension.
 * @throws std::runtime_error For HDF5 input or output in a CSV-only build.
 */
Format format_of(const std::string& path)
{
    if (ends_with(path, ".csv")) return Format::csv;
    if (ends_with(path, ".h5") || ends_with(path, ".hdf5")) {
#ifdef HDF5_ENABLE
        return Format::hdf5;
#else
        throw std::runtime_error("HDF5 requires a build with HDF5_TEST=1");
#endif
    }
    throw std::invalid_argument("Unknown trajectory extension: " + path);
}
}

Schema detect_schema(const std::string& path)
{
    if (format_of(path) == Format::csv) {
        if (ends_with(path, "trajectory.csv")) return Schema::v2;
        if (ends_with(path, "simData.csv")) return Schema::legacy;
        throw std::invalid_argument("Expected trajectory.csv or simData.csv: " + path);
    }
#ifdef HDF5_ENABLE
    H5::H5File file(path, H5F_ACC_RDONLY);
    const auto present = H5Lexists(file.getId(), "schema_version", H5P_DEFAULT);
    if (present < 0) throw std::runtime_error("Cannot inspect schema: " + path);
    return present ? Schema::v2 : Schema::legacy;
#else
    throw std::runtime_error("HDF5 support disabled");
#endif
}

std::unique_ptr<Reader> open_trajectory(const std::string& path)
{
    if (detect_schema(path) == Schema::legacy) return open_legacy(path);
    if (ends_with(path, ".csv")) return open_v2_csv(path);
#ifdef HDF5_ENABLE
    return open_v2_hdf5(path);
#else
    throw std::runtime_error("HDF5 support disabled");
#endif
}

std::string trajectory_name(Layout layout, bool relaxation)
{
    std::string name = std::to_string(layout.particle_count) + (relaxation ? "_RELAX" : "_");
    if (layout.format == Format::hdf5) return name + "data.h5";
    return name + (layout.schema == Schema::v2 ? "trajectory.csv" : "simData.csv");
}

std::unique_ptr<Writer> create_trajectory(const std::string& path, Layout layout)
{
    if (format_of(path) != layout.format)
        throw std::invalid_argument("Format disagrees with trajectory path: " + path);
    if (layout.schema == Schema::legacy) return create_legacy(path, layout.particle_count);
    if (layout.format == Format::csv) return create_v2_csv(path, layout.particle_count);
#ifdef HDF5_ENABLE
    return create_v2_hdf5(path, layout.particle_count);
#else
    throw std::runtime_error("HDF5 support disabled");
#endif
}
} // namespace decco::io
