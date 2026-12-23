#pragma once

#ifndef UTILS_HPP
#define UTILS_HPP

#include "geometry.hpp"
#include "linalg.hpp"
#include "vec3.hpp"
#include "formatting.hpp"
#include "random_engine.hpp"
#include "random_sampling.hpp"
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


// Compatibility for existing users of Utils.hpp.
using random_engine::seed_generators;
using random_engine::serialize_rng_state;
using random_engine::restore_rng_state;
using random_engine::shared_rng_state;
using random_engine::random_gaussian;
using random_engine::rand_between;
using random_engine::rand_int_between;
using random_sampling::rand_unit_vec3;
using random_sampling::rand_vec3;
using random_sampling::max_bolt_dist;
using random_sampling::lognorm_dist;
using geometry::to_double3;
using geometry::to_vec3;
using geometry::line_sphere_intersect;
using geometry::local_coordinates;
using geometry::perpendicular_shift;

int extractNumberFromString(const std::string& s);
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

#endif
