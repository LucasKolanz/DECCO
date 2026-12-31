#pragma once
#include "interaction_models.hpp"

namespace interactions {
/// Empty tags carry the selected physics through a job without runtime state.
template<const InteractionModels& Models>
struct Physics {
    static constexpr auto contact = Models.contact_model;
    static constexpr auto attraction = Models.attraction_model;

    // Legacy jobs re-read input on construction and after a failed collision.
    static void check_input(InteractionModels input)
    {
        if (input.contact_model != contact || input.attraction_model != attraction)
            throw std::invalid_argument("Interaction models changed while loading the job");
    }
};

using LinearVdw = Physics<linear_vdw>;
using LinearNone = Physics<linear_none>;
using Wada = Physics<wada>;

/// Invoke a typed workflow once. Each specialization calls its kernels directly.
template<class Workflow>
decltype(auto) dispatch(InteractionModels models, Workflow&& workflow)
{
    models.validate();
    if (models.uses_wada()) return workflow(Wada{});
    if (models.dry_linear()) return workflow(LinearNone{});
    return workflow(LinearVdw{});
}
} // namespace interactions
