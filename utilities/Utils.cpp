#include "Utils.hpp"
#include "linalg.hpp"
#include "vec3.hpp"

#include <cctype>
#include <cmath>
#include <exception>

using linalg::aliases::double3;
using linalg::aliases::double3x3;
using linalg::cross;
using linalg::normalize;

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


int extractNumberFromString(const std::string& s) 
{
    size_t length = s.length();
    size_t index = length;

    // Move backwards through the string to find where the digits start
    while (index > 0 && std::isdigit(static_cast<unsigned char>(s[index - 1]))) {
        --index;
    }

    if (index == length) {
        // No digits found at the end
        return -1;  // Return -1 or handle as appropriate
    }

    std::string numeric_part = s.substr(index);
    try {
        return std::stoi(numeric_part);
    } catch (const std::exception&) {
        // Handle conversion errors
        return -1;
    }
}

// Convert from vec3 to double3
double3
to_double3(const vec3& vec)
{
    return {vec.x, vec.y, vec.z};
}

// Convert from double3 to vec3
vec3
to_vec3(const double3& vec)
{
    return {vec.x, vec.y, vec.z};
}


// I got this from https://en.wikipedia.org/wiki/Line%E2%80%93sphere_intersection
bool
line_sphere_intersect(const vec3& position, const vec3& velocity, const vec3& center, const double radius)
{
    vec3 direction = velocity.normalized();

    double grad = direction.dot((position - center)) * direction.dot((position - center)) -
                  ((position - center).normsquared() - radius * radius);

    // If I ever want the distance to the two intersections:
    // double d1 = -u_vec.dot(origin - center) + sqrtf(grad);
    // double d2 = -u_vec.dot(origin - center) - sqrtf(grad);
    // std::cout << '\t' << d1 << '\t' << d2 << '\n';

    if (grad < 0) {
        // std::cout << "Position"; position.print();
        // std::cout << "Direction"; direction.print();
        // std::cout << "Target"; center.print();
        // std::cout << "Radius " << radius << '\n';
        // std::cout << "Grad " << grad << '\n';
        return false;
    } else {
        // std::cout << "Intersection exists.";
        return true;
    }
}


// Generate a vector orthogonal to the given
double3x3
local_coordinates(const double3& x)
{
    const auto& x_hat = normalize(x);
    const auto& y_hat = cross(x_hat, double3(0, 0, 1));
    const auto& z_hat = cross(y_hat, x_hat);

    return double3x3(x_hat, normalize(y_hat), normalize(z_hat));
}


vec3
perpendicular_shift(const double3x3 local_basis, const double y, const double z)
{
    return to_vec3(local_basis.y * y + local_basis.z * z);
}

void
print_m33(double3x3& m33)
{
    for (const auto& row : m33) {
        for (const auto& el : row) { std::cout << '\t' << el; }
        std::cout << "\n";
    }
}

std::string
vec_string(const double3 vec)
{
    return '(' + std::to_string(vec.x) + ',' + std::to_string(vec.y) + ',' + std::to_string(vec.z) + ')';
}

// // Print anything:
// template <typename theType>
// void print(theType value)
// {
//  std::cerr << value;
// }

// Ask a yes or no question:
bool
input(const std::string& question)
{
    char answer;
    std::cerr << question;
    std::cin >> answer;
    if (answer == 'y') {
        return true;
    } else {
        return false;
    }
}
