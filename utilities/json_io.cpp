/**
 * @file json_io.cpp
 * @brief Loads input.json and reports file and parse failures with the resolved path.
 * @details The reader accepts a directory and resolves input.json before parsing. Open and syntax
 * errors terminate this process. Conversion of individual settings happens later, where the
 * destination type is known.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#include "json_io.hpp"
#include <cstdlib>
#include <fstream>
#include <iostream>

namespace json_io {

nlohmann::json read_input(const std::string& directory)
{
    // Callers pass either a job directory or an empty path for the current directory.
    const std::string json_file = directory.empty() || directory.back() == '/'
        ? directory + "input.json" : directory + "/input.json";
    std::ifstream ifs(json_file);
    if (!ifs.is_open())
    {
        std::cerr << "ERROR: could not open input JSON file:\n"
                  << json_file << std::endl;
        std::exit(-1);
    }

    try {
        return nlohmann::json::parse(ifs);
    } catch (const nlohmann::json::parse_error& e) {
        std::cerr << "JSON parse error in " << json_file << ":\n"
                  << e.what() << std::endl;
        std::exit(-1);
    }
}

} // namespace json_io
