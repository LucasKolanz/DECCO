#pragma once

#ifndef UTILS_HPP
#define UTILS_HPP

#include "linalg.hpp"
#include "vec3.hpp"
#include "formatting.hpp"
#include <cassert>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

template <typename T>
void checked_copy(
    T* dst,
    int dst_size,
    int dst_start,
    const T* src,
    int src_size,
    int count,
    const char* name
)
{

    assert(dst != nullptr);
    assert(src != nullptr);

    if (dst_start < 0 || count < 0 ||
        src_size < count ||
        dst_start > dst_size ||
        count > dst_size - dst_start)
    {
        std::cerr << "BAD COPY: " << name << "\n"
                  << "  dst_size  = " << dst_size << "\n"
                  << "  dst_start = " << dst_start << "\n"
                  << "  src_size  = " << src_size << "\n"
                  << "  count     = " << count << "\n";
        std::abort();
    }

    std::memcpy(&dst[dst_start], src, sizeof(T) * count);

}

// template <typename T>
// void checked_copy(
//     T* dst,
//     int dst_size,
//     int dst_start,
//     const T* src,
//     int src_size,
//     int count,
//     const char* name
// )
// {
//     assert(dst != nullptr);
//     assert(src != nullptr);

//     if (dst_start < 0 || count < 0 ||
//         src_size < count ||
//         dst_size < dst_start + count)
//     {
//         std::cerr << "BAD COPY: " << name << "\n"
//                   << "  dst_size  = " << dst_size << "\n"
//                   << "  dst_start = " << dst_start << "\n"
//                   << "  src_size  = " << src_size << "\n"
//                   << "  count     = " << count << "\n";
//         std::abort();
//     }

//     std::memcpy(&dst[dst_start], src, sizeof(T) * count);
// }


void seed_generators(std::size_t seed);

/// Capture this rank's engine without consuming a draw.
std::string serialize_rng_state();
/// Restore this rank's engine. Invalid state throws and leaves the engine intact.
void restore_rng_state(const std::string& state);
/// Collective on MPI_COMM_WORLD. All ranks must call at the same save boundary.
/// Throws on every rank if a single shared state cannot represent all ranks.
std::string shared_rng_state();

int extractNumberFromString(const std::string& s);
// Convert from vec3 to linalg::aliases::double3
linalg::aliases::double3 to_double3(const vec3& vec);
// Convert from linalg::aliases::double3 to vec3
vec3 to_vec3(const linalg::aliases::double3& vec);
double random_gaussian(const double mean = 0, const double standard_deviation = 1);
// I got this from https://en.wikipedia.org/wiki/Line%E2%80%93sphere_intersection
bool line_sphere_intersect(const vec3& position, const vec3& velocity, const vec3& center, const double radius);
// Generate a vector orthogonal to the given
linalg::aliases::double3x3 local_coordinates(const linalg::aliases::double3& x);
vec3 perpendicular_shift(const linalg::aliases::double3x3 local_basis, const double y, const double z);
void print_m33(linalg::aliases::double3x3& m33);
std::string vec_string(const linalg::aliases::double3 vec);
// Compatibility for callers still using the original Utils API.
inline std::string dToSci(double value) { return formatting::scientific(value, 6); }
inline std::string vToSci(vec3 value) { return formatting::scientific(value, 6); }
inline std::string scientific(double value) { return formatting::scientific(value); }
inline std::string scientific(vec3 value) { return formatting::scientific(value); }
inline std::string rounder(double value, int digits) { return formatting::decimal_prefix(value, digits); }
inline void titleBar(std::string title) { formatting::title_bar(title); }

// Ask a yes or no question:
bool input(const std::string& question);
double rand_between(const double min, const double max);
int rand_int_between(const int min, const int max);
// Returns a random unit vector.
vec3 rand_unit_vec3();
// // Returns a vector within the desired radius, and optionally outside an inner radius (shell).
vec3 rand_vec3(double outer_radius, double inner_radius = 0);
// @brief - returns maxwell boltzmann probability density function value
//          @param x where @param a = sqrt(K*T/m) where K is boltzmanns constant
//          T is tempurature and m is mass.
double mbdpdf(double a, double x);
// @brief - returns a velocity from the maxwell boltzmann distribution given 
//          @param a, which is the same as @param a from mbdpdf()
double max_bolt_dist(double a);
double lndpdf(double a,double sigma,double a_max);
double lognorm_dist(double a_max,double sigma);

#endif