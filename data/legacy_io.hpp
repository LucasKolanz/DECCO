/**
 * @file legacy_io.hpp
 * @brief Legacy wide CSV and flat HDF5 trajectories.
 * @details Use these factories to access wide CSV rows or flat HDF5 arrays through the same frame
 * interface as v2. Collider also has a separate legacy simulation output path through DECCOData.
 * @see @ref decco_data_guide
 * @ingroup decco_data
 */

#pragma once

#include "data_io.hpp"
#include <memory>
#include <string>

namespace decco::io {

/**
 * @brief Opens a prefixed simData.csv or legacy HDF5 file.
 * @param[in] path Primary trajectory path.
 * @return An owning reader. Reads time only when energy is available.
 */
std::unique_ptr<Reader> open_legacy(const std::string& path);

/// @brief Configures legacy HDF5 output. Keep defaults for CSV.
struct LegacyOptions {
    std::size_t capacity = 0;  ///< HDF5 frame capacity. Zero selects extensible datasets.
    std::string sim_info;      ///< Optional sim_info attribute on the constants dataset.
};

/**
 * @brief Creates a prefixed simData.csv or legacy HDF5 file.
 * @param[in] path Fresh output path. Reserve companion names for CSV.
 * @param[in] particles Positive particle count for the stage.
 * @param[in] options HDF5 allocation and metadata settings.
 * @note Legacy output validates supplied steps but stores no step field. Pair time with energy on every save or omit both throughout.
 * @return A writer awaiting its particle constants.
 * @see Writer::append_frame()
 */
std::unique_ptr<Writer> create_legacy(const std::string& path,
                                      std::size_t particles,
                                      LegacyOptions options = {});

} // namespace decco::io
