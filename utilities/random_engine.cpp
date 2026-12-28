/**
 * @file random_engine.cpp
 * @brief Encodes the versioned engine state and synchronizes draws across ranks.
 * @details Each draw advances the local engine before rank zero broadcasts its value. Comparing
 * serialized states catches divergence that a shared return value could conceal. Temporary
 * distributions leave no cached sample outside the saved engine.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#include "random_engine.hpp"
#include "MPI_utilities.hpp"

#include <cstdint>
#include <iostream>
#include <locale>
#include <random>
#include <sstream>
#include <stdexcept>

namespace random_engine {
namespace {
// Distributions are local to each call. No cached variates survive a draw.
using Engine = std::mt19937_64;
Engine random_generator;
constexpr char rng_version[] = "DECCO-RNG-v1-mt19937_64";

/**
 * @brief Detects accidental changes to a saved engine, including a truncated final number.
 * @param[in] payload Serialized engine text without the version and checksum fields.
 * @return The 64-bit FNV-1a checksum compared before parsing the engine state.
 */
std::uint64_t state_checksum(const std::string& payload)
{
    std::uint64_t hash = 14695981039346656037ULL;
    for (unsigned char byte : payload) {
        hash ^= byte;
        hash *= 1099511628211ULL;
    }
    return hash;
}
} // namespace

void seed_generators(std::size_t seed)
{
    MPIsafe_print(std::cerr,"SEEDING GENERATORS!! seed of "+std::to_string(seed)+"\n");
    random_generator.seed(seed);
}

std::string serialize_rng_state()
{
    std::ostringstream stream;
    stream.imbue(std::locale::classic());
    if (!(stream << random_generator))
        throw std::runtime_error("Unable to serialize random engine");
    const auto payload = stream.str();
    return std::string(rng_version) + " " + std::to_string(state_checksum(payload))
           + " " + payload;
}

void restore_rng_state(const std::string& state)
{
    const std::string prefix = std::string(rng_version) + " ";
    if (state.compare(0, prefix.size(), prefix) != 0)
        throw std::invalid_argument("Unsupported random engine or state version");
    const auto split = state.find(' ', prefix.size());
    if (split == std::string::npos)
        throw std::invalid_argument("Missing random engine state");
    const auto payload = state.substr(split + 1);
    if (state.substr(prefix.size(), split - prefix.size()) !=
        std::to_string(state_checksum(payload)))
        throw std::invalid_argument("Random engine state checksum mismatch");

    std::istringstream stream(payload);
    stream.imbue(std::locale::classic());
    // Validate the complete payload before replacing the live stream.
    Engine restored;
    if (!(stream >> restored) || stream.peek() != std::char_traits<char>::eof())
        throw std::invalid_argument("Malformed random engine state");
    random_generator = restored;
}

std::string shared_rng_state()
{
    const auto local = serialize_rng_state();
#ifdef MPI_ENABLE
    auto root = local;
    MPIsafe_bcast_string(root, 0);
    if (!MPIsafe_all_true(local == root))
        throw std::runtime_error("Random engine states differ across MPI ranks");
#endif
    return local;
}

double random_gaussian(double mean, double standard_deviation)
{
    // A persistent distribution could cache a variate outside the checkpoint.
    std::normal_distribution<double> distribution(mean, standard_deviation);
    double value = distribution(random_generator);
    MPIsafe_bcast_double(value, 0);
    return value;
}

double rand_between(double min, double max)
{
    const double f = std::generate_canonical<double, 53>(random_generator);
    double value = min + f * (max - min);
    MPIsafe_bcast_double(value, 0);
    return value;
}

int rand_int_between(int min, int max)
{
    std::uniform_int_distribution<> distribution(min, max);
    int value = distribution(random_generator);
    MPIsafe_bcast_int(value, 0);
    return value;
}

} // namespace random_engine
