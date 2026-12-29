/**
 * @file v2_csv.hpp
 * @brief Version 2 CSV particle, trajectory and energy tables.
 * @details Pass the primary trajectory name so the backend can derive its particle and energy
 * companions. The reader indexes complete blocks and permits sparse energy samples.
 * @see @ref decco_data_guide
 * @ingroup decco_data
 */

#pragma once
#include "data_io.hpp"
#include <memory>
#include <string>

namespace decco::io {
/**
 * @brief Opens a prefixed trajectory.csv file.
 * @param[in] trajectory Primary trajectory path.
 * @return An owning reader. Indexes save offsets and matches available diagnostics by step and time.
 */
std::unique_ptr<Reader> open_v2_csv(const std::string& trajectory);
/**
 * @brief Creates a prefixed trajectory.csv file.
 * @param[in] trajectory Fresh output path. Reserve companion names for CSV.
 * @param[in] particles Positive particle count for the stage.
 * @return A writer awaiting its particle constants.
 * @see Writer::append_frame()
 */
std::unique_ptr<Writer> create_v2_csv(const std::string& trajectory, std::size_t particles);
}
