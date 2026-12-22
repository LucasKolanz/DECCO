

#include <cctype>
#include <cmath>
#include <random>
#include <cstdint>
#include <locale>
#include <sstream>
#include <stdexcept>
#ifdef MPI_ENABLE
#include <mpi.h>
#endif

#include "Utils.hpp"
#include "MPI_utilities.hpp"
#include "linalg.hpp"
#include "vec3.hpp"



using linalg::aliases::double3;
using linalg::aliases::double3x3;
using linalg::cross;
using linalg::normalize;

namespace {
// Distributions are local to each call. No cached variates survive a draw.
using Engine = std::mt19937_64;
Engine random_generator;
constexpr char rng_version[] = "DECCO-RNG-v1-mt19937_64";

// Detect accidental edits, including truncation inside the last number.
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
    const int matches = local == root;
    int all_match = 0;
    MPI_Allreduce(&matches, &all_match, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if (!all_match)
        throw std::runtime_error("Random engine states differ across MPI ranks");
#endif
    return local;
}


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

// inline double
// lin_rand()


double
random_gaussian(const double mean, const double standard_deviation)
{
    std::normal_distribution<double> d(mean, standard_deviation);

    double rand_double = d(random_generator);
    MPIsafe_bcast_double(rand_double,/*rank=*/0);

    return rand_double;
}

double
rand_between(const double min, const double max)
{
    const double f = std::generate_canonical<double, 53>(random_generator);
    double rand_double = min + f * (max - min);
    MPIsafe_bcast_double(rand_double,/*rank=*/0);

    return rand_double;
}

int
rand_int_between(const int min, const int max)
{
    std::uniform_int_distribution<> dist(min, max);

    int rand = dist(random_generator);
    MPIsafe_bcast_int(rand, /*rank=*/0);

    // std::cerr<<"Chose value of "<<rand<<" between "<<min<<" and "<<max<<std::endl;
    return rand;
}

// Returns a random unit vector.
//IMPORTANT: calling random_gaussian() in the call to vec3()
//      ex: vec3 rand_dir = vec3(random_gaussian(), random_gaussian(), random_gaussian());
//  will potentially give different results on different systems because the states of these 
//  random calls are tied together, but the order in which the calls to random_gaussian 
//  happen are not necessarily going to be the same each time.
vec3
rand_unit_vec3()
{
    //random_gaussian is MPIsafe so no need to send stuff here
    double x = random_gaussian();
    double y = random_gaussian();
    double z = random_gaussian();
    return vec3(x, y, z).normalized();
}

// // Returns a vector within the desired radius, and optionally outside an inner radius (shell).
//MPIsafe
vec3
rand_vec3(double outer_radius, double inner_radius)
{
    //rand_between and rand_unit_vec3 are MPIsafe
    double r3 = outer_radius * outer_radius * outer_radius;
    double r = cbrt(rand_between(inner_radius, r3));
    return rand_unit_vec3() * r;
}

// @brief - returns maxwell boltzmann probability density function value
//          @param x where @param a = sqrt(K*T/m) where K is boltzmanns constant
//          T is tempurature and m is mass.
double mbdpdf(double a, double x)
{
    return std::sqrt(2/M_PI)*(std::pow(x,2)/std::pow(a,3))*std::exp(-(std::pow(x,2))/(2*std::pow(a,2)));
}

// @brief - returns a velocity from the maxwell boltzmann distribution given 
//          @param a, which is the same as @param a from mbdpdf()
double max_bolt_dist(double a)
{
    double v0,Fv0,sigma,test;
    double maxVal;
    
    sigma = a*std::sqrt((3*M_PI-8)/M_PI);
    maxVal = mbdpdf(a,a*M_SQRT2);

    do
    {
        Fv0 = rand_between(0,20*M_SQRT2*a*sigma);
        v0 = Fv0/(a*M_SQRT2);
        test = rand_between(0,maxVal);
    }while(test > mbdpdf(a,v0));
    
    return v0;
}

double lndpdf(double a,double sigma,double a_max)
{
    //M_2_SQRTPI is 2/sqrt(pi)
    return M_2_SQRTPI/(a*sigma*2*M_SQRT2)*
            std::exp(-std::pow(log(a/a_max)-std::pow(sigma,2),2)/(2*std::pow(sigma,2)));
}

//a_max is the value with the max probability (the mode)
//sigma is the standard deviation
//MPIsafe
double lognorm_dist(double a_max,double sigma)
{
    double Fa0,a0,test,maxVal;

    maxVal = lndpdf(a_max,sigma,a_max);

    do
    {
        Fa0 = rand_between(0,20*a_max*sigma);
        a0 = Fa0/(a_max);
        test = rand_between(0,maxVal);
    }while(test > lndpdf(a0,sigma,a_max));
    
    return a0;
}
