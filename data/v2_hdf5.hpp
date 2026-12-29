/**
 * @file v2_hdf5.hpp
 * @brief Version 2 typed HDF5 datasets, available with HDF5_ENABLE.
 * @details A single file holds the stage. Choose a positive capacity only when the maximum number
 * of saves is known. The stored frame count determines which rows a reader may use.
 * @see @ref decco_data_guide
 * @ingroup decco_data
 */

#pragma once
#ifdef HDF5_ENABLE
#include "data_io.hpp"
#include <memory>
#include <string>

namespace decco::io {
/**
 * @brief Opens a v2 HDF5 file.
 * @param[in] path Primary trajectory path.
 * @return An owning reader. Uses frame_count to exclude unused capacity.
 */
std::unique_ptr<Reader> open_v2_hdf5(const std::string& path);
/**
 * @brief Creates a v2 HDF5 file.
 * @param[in] path Fresh HDF5 output path.
 * @param[in] particles Positive particle count for the stage.
 * @param[in] capacity Reserved saves, or zero for extensible storage.
 * @return A writer awaiting its particle constants.
 * @see Writer::append_frame()
 */
std::unique_ptr<Writer> create_v2_hdf5(const std::string& path,
                                       std::size_t particles, std::size_t capacity = 0);
}
#endif
