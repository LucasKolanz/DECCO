#pragma once

#include "vec3.hpp"

namespace random_sampling {

// All samplers use the shared random_engine stream in draw order.
vec3 rand_unit_vec3();

// Legacy convention: the lower bound is already in cubed-radius units.
vec3 rand_vec3(double outer_radius, double inner_radius = 0);

// Maxwell-Boltzmann speed, with a = sqrt(k_B T / m).
double max_bolt_dist(double a);

// Lognormal sampler parameterized by the mode and log-space standard deviation.
double lognorm_dist(double mode, double sigma);

} // namespace random_sampling
