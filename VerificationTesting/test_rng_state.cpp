#include <cassert>
#include <cmath>
#include <random>
#include <locale>
#include <sstream>
#include <cstdint>
#include "../utilities/random_engine.hpp"
#include "../utilities/random_sampling.hpp"
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef MPI_ENABLE
#include <mpi.h>
#endif
#include "../utilities/Utils.hpp"
#include "../utilities/MPI_utilities.hpp"

namespace {
std::vector<double> mixed_draws()
{
    std::vector<double> values;
    for (int i = 0; i < 64; ++i) {
        const double u = rand_between(-2.0, 3.0);
        const int j = rand_int_between(-4, 8);
        assert(u >= -2.0 && u <= 3.0);
        assert(j >= -4 && j <= 8);
        values.push_back(u);
        values.push_back(j);
        values.push_back(random_gaussian(2.0, 0.5));
        const auto position = rand_vec3(2.0);
        values.push_back(position.x);
        values.push_back(position.y);
        values.push_back(position.z);
        values.push_back(lognorm_dist(1.0, 0.2));
        values.push_back(max_bolt_dist(1.0));
    }
    return values;
}

void reject(const std::string& bad)
{
    const auto before = serialize_rng_state();
    try {
        restore_rng_state(bad);
        assert(false && "Accepted invalid RNG state");
    } catch (const std::invalid_argument&) {
        assert(serialize_rng_state() == before);
    }
}

// Independent engine and analytical acceptance ratios catch changes that
// replaying the same sampler twice would miss. Use the local standard library
// for normal variates, since their implementation varies across platforms.
void sampling_baseline()
{
    constexpr unsigned seed = 101;
    seed_generators(seed);
    std::mt19937_64 engine(seed);
    auto uniform = [&] { return std::generate_canonical<double, 53>(engine); };
    auto normal = [&] { return std::normal_distribution<double>{}(engine); };
    const double pi = std::acos(-1.0);
    const double speed_scale = std::sqrt((3*pi-8)/pi);
    constexpr double sigma = 0.2;
    for (int i = 0; i < 16; ++i) {
        const double radius = std::cbrt(8 * uniform());
        const double x = normal();
        const double y = normal();
        const double z = normal();
        const double length = std::sqrt(x*x + y*y + z*z);
        const auto position = rand_vec3(2);
        assert(std::abs(position.x - radius*x/length) < 1e-13);
        assert(std::abs(position.y - radius*y/length) < 1e-13);
        assert(std::abs(position.z - radius*z/length) < 1e-13);

        // Maxwell density relative to its peak at sqrt(2), for a = 1.
        double speed;
        do {
            speed = 20 * speed_scale * uniform();
        } while (uniform() > 0.5 * speed*speed * std::exp(1 - 0.5*speed*speed));
        assert(std::abs(max_bolt_dist(1.0) - speed) < 1e-13);

        // Lognormal density relative to its mode at radius 1.
        double size, scaled_log;
        do {
            size = 20 * sigma * uniform();
            scaled_log = std::log(size) / sigma;
        } while (uniform() > std::exp(-0.5 * scaled_log * scaled_log));
        assert(std::abs(lognorm_dist(1.0, sigma) - size) < 1e-13);
        assert(rand_between(0, 1) == uniform());
    }
}

// Build a pre-extraction v1 checkpoint independently of the production writer.
std::string v1_checkpoint(const std::mt19937_64& engine)
{
    std::ostringstream stream;
    stream.imbue(std::locale::classic());
    stream << engine;
    const auto payload = stream.str();
    std::uint64_t checksum = 14695981039346656037ULL;
    for (unsigned char byte : payload) {
        checksum ^= byte;
        checksum *= 1099511628211ULL;
    }
    return "DECCO-RNG-v1-mt19937_64 " + std::to_string(checksum) + " " + payload;
}

void engine_compatibility()
{
    std::mt19937_64 reference(101);
    random_engine::seed_generators(101);
    assert(random_engine::serialize_rng_state() == v1_checkpoint(reference));
    // Advance beyond one full engine block before simulating a restart.
    reference.discard(400);
    const auto saved = v1_checkpoint(reference);
    random_engine::restore_rng_state(saved);
    assert(random_engine::shared_rng_state() == saved);
    for (int i = 0; i < 16; ++i) {
        const double f = std::generate_canonical<double, 53>(reference);
        assert(random_engine::rand_between(-2, 3) == -2 + f * 5);
        const int integer = std::uniform_int_distribution<>(-4, 8)(reference);
        assert(random_engine::rand_int_between(-4, 8) == integer);
        const double normal = std::normal_distribution<double>(2, 0.5)(reference);
        assert(random_engine::random_gaussian(2, 0.5) == normal);
        assert(serialize_rng_state() == v1_checkpoint(reference));
    }
}

void sampling_restart()
{
    seed_generators(731);
    const auto saved = shared_rng_state();
    const auto direction = random_sampling::rand_unit_vec3();
    const auto position = random_sampling::rand_vec3(3.0, 0.125);
    const double speed = random_sampling::max_bolt_dist(2.5);
    const double size = random_sampling::lognorm_dist(2.0, 0.75);
    const auto end = shared_rng_state();

    // Independently consume the same draws, including rejected candidates.
    std::mt19937_64 reference(731);
    auto uniform = [&] { return std::generate_canonical<double, 53>(reference); };
    auto check_vector = [&](const vec3& actual, double radius) {
        const double x = std::normal_distribution<double>{}(reference);
        const double y = std::normal_distribution<double>{}(reference);
        const double z = std::normal_distribution<double>{}(reference);
        const double length = std::sqrt(x*x + y*y + z*z);
        assert(std::abs(actual.x - radius*x/length) < 1e-13);
        assert(std::abs(actual.y - radius*y/length) < 1e-13);
        assert(std::abs(actual.z - radius*z/length) < 1e-13);
    };
    check_vector(direction, 1);
    check_vector(position, std::cbrt(0.125 + uniform() * (27 - 0.125)));
    const double pi = std::acos(-1.0);
    double v, ratio;
    do {
        v = 20 * 2.5 * std::sqrt((3*pi - 8)/pi) * uniform();
        const double scaled = v*v / (2 * 2.5 * 2.5);
        ratio = scaled * std::exp(1 - scaled);
    } while (uniform() > ratio);
    assert(std::abs(speed - v) < 1e-12);
    double r;
    do {
        r = 20 * 0.75 * uniform();
        const double scaled = std::log(r / 2.0) / 0.75;
        ratio = std::exp(-0.5 * scaled * scaled);
    } while (uniform() > ratio);
    assert(std::abs(size - r) < 1e-13);
    assert(end == v1_checkpoint(reference));

    // Replay through the compatibility names and check the exact engine position.
    restore_rng_state(saved);
    const auto d = rand_unit_vec3();
    const auto p = rand_vec3(3.0, 0.125);
    assert(d.x == direction.x && d.y == direction.y && d.z == direction.z);
    assert(p.x == position.x && p.y == position.y && p.z == position.z);
    assert(max_bolt_dist(2.5) == speed);
    assert(lognorm_dist(2.0, 0.75) == size);
    assert(shared_rng_state() == end);
}

void check()
{
    engine_compatibility();
    sampling_baseline();
    sampling_restart();
    seed_generators(101);
    const auto initial = shared_rng_state();
    const auto uniform = rand_between(0, 1);
    assert(serialize_rng_state() != initial);
    seed_generators(101);
    assert(serialize_rng_state() == initial);
    assert(rand_between(0, 1) == uniform);
    random_gaussian();
    rand_int_between(0, 100);
    const auto saved = shared_rng_state();
    assert(saved == serialize_rng_state());
    assert(saved.find_first_of(",\r\n") == std::string::npos);
    const auto expected = mixed_draws();
    const auto final_state = shared_rng_state();

    seed_generators(42);
    restore_rng_state(saved);
    assert(serialize_rng_state() == saved);
    const auto actual = mixed_draws();
    assert(actual == expected);
    assert(shared_rng_state() == final_state);

    reject("");
    reject("unknown " + saved);
    reject(saved.substr(0, saved.size()-1));
    reject(saved + " 1");
    auto damaged = saved;
    damaged.back() = damaged.back() == '1' ? '2' : '1';
    reject(damaged);

#ifdef MPI_ENABLE
    if (getSize() > 1) {
        seed_generators(100 + getRank());
        try {
            shared_rng_state();
            assert(false && "Accepted distinct rank states");
        } catch (const std::runtime_error&) {}
        restore_rng_state(saved);
        assert(shared_rng_state() == saved);
    }
#endif
}
}

int main(int argc, char** argv)
{
#ifdef MPI_ENABLE
    MPI_Init(&argc, &argv);
#endif
    check();
    MPIsafe_print(std::cout, "RNG state checks passed.\n");
#ifdef MPI_ENABLE
    MPI_Finalize();
#endif
}
