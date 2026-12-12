#include <cassert>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef MPI_ENABLE
#include <mpi.h>
#endif
#include "../utilities/Utils.hpp"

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

void check()
{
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
