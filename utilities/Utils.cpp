#include "Utils.hpp"
#include "linalg.hpp"

#include <cctype>
#include <exception>

using linalg::aliases::double3;
using linalg::aliases::double3x3;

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
