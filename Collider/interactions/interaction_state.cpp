/**
 * @file interaction_state.cpp
 * @brief Allocates Wada state and remaps packed rows during aggregate growth.
 * @ingroup decco_interactions
 */
#include "interaction_state.hpp"
#include <algorithm>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>

namespace {
constexpr auto particle_fields = std::make_tuple(
    &WadaState::nu, &WadaState::G, &WadaState::E,
    &WadaState::gamma, &WadaState::density, &WadaState::q);
constexpr auto pair_fields = std::make_tuple(
    &WadaState::a0, &WadaState::reducedE, &WadaState::reducedG,
    &WadaState::reducedGstar, &WadaState::reducedR, &WadaState::reducedGamma);

template<class Tuple, class Function>
void each(const Tuple& fields, Function fn)
{
    std::apply([&](auto... field) { (fn(field), ...); }, fields);
}
} // namespace

bool WadaState::matches(std::size_t particles, std::size_t pairs) const noexcept
{
    bool valid = n_hats.size() == 2 * pairs;
    each(particle_fields, [&](auto field) { valid &= (this->*field).size() == particles; });
    each(pair_fields, [&](auto field) { valid &= (this->*field).size() == pairs; });
    return valid;
}

void WadaState::allocate(std::size_t particles, std::size_t pairs)
{
    if (matches(particles, pairs)) return;
    if (!matches(0, 0)) throw std::logic_error("Inconsistent Wada storage");
    WadaState next;
    each(particle_fields, [&](auto field) { (next.*field).resize(particles); });
    each(pair_fields, [&](auto field) { (next.*field).resize(pairs); });
    next.n_hats.resize(2 * pairs);
    *this = std::move(next);
}

void WadaState::append(const WadaState& source, std::size_t offset)
{
    each(particle_fields, [&](auto field) {
        const auto& values = source.*field;
        std::copy(values.begin(), values.end(), (this->*field).begin() + offset);
    });

    // Each incoming row starts with offset new cross pairs, followed by the
    // original internal pairs in order. Normals use two entries per pair.
    auto copy_rows = [&](auto field, std::size_t width) {
        auto& out = this->*field;
        const auto& in = source.*field;
        using Value = typename std::decay_t<decltype(out)>::value_type;
        std::size_t from = 0;
        std::size_t to = offset < 2 ? 0 : width * (offset * (offset - 1) / 2);
        for (std::size_t row = 0; row < source.q.size(); ++row) {
            std::fill_n(out.begin() + to, width * offset, Value{});
            to += width * offset;
            if (row) std::copy_n(in.begin() + from, width * row, out.begin() + to);
            from += width * row;
            to += width * row;
        }
    };
    each(pair_fields, [&](auto field) { copy_rows(field, 1); });
    copy_rows(&WadaState::n_hats, 2);
}
