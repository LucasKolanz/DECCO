/**
 * @file interaction_dispatch.hpp
 * @brief Bind a validated model selection to a typed workflow.
 * @ingroup decco_interactions
 */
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

/// @brief Invoke a workflow once with the selected physics tag.
/// @tparam Workflow Callable accepting all three tags with a common return type.
/// @param[in] models Contact and additional attraction for the job.
/// @param[in] workflow Callable that carries the tag through the stage loop.
/// @return The result of the selected invocation.
/// @throws std::invalid_argument If the model pair is unsupported.
/// @see @ref decco_interaction_guide
template<class Workflow>
decltype(auto) dispatch(InteractionModels models, Workflow&& workflow)
{
    models.validate();
    if (models.uses_wada()) return workflow(Wada{});
    if (models.dry_linear()) return workflow(LinearNone{});
    return workflow(LinearVdw{});
}
} // namespace interactions
