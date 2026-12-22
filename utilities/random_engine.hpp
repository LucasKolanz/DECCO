#pragma once

#include <cstddef>
#include <string>

namespace random_engine {

// One engine per process. Call from a single thread on each rank.
void seed_generators(std::size_t seed);

/// Capture this rank's engine without consuming a draw.
std::string serialize_rng_state();
/// Restore this rank's engine. Invalid state throws and leaves the engine intact.
void restore_rng_state(const std::string& state);
/// Collective on MPI_COMM_WORLD. All ranks must call at the same save boundary.
/// Throws on every rank if a single shared state cannot represent all ranks.
std::string shared_rng_state();

// All ranks advance their engines in the same order and receive rank zero's value.
double random_gaussian(double mean = 0, double standard_deviation = 1);
double rand_between(double min, double max);
int rand_int_between(int min, int max);

} // namespace random_engine
