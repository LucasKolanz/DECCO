/**
 * @file interaction_initialization.cpp
 * @brief Orders the material, radius, mass, pair and initial force calculations.
 * @ingroup decco_interactions
 */
#include "interaction_initialization.hpp"
#include "interaction_validation.hpp"
#include "../ball_group.hpp"

void interactions::allocate_storage(Ball_group& state)
{
    const auto& a = state.attrs;
    if (a.interactions.models.capabilities().wada_state)
        state.allocate_group_JKR(a.num_particles);
    validate_storage(state);
}

void interactions::initialize_material(Ball_group& state)
{
    allocate_storage(state);
    const auto& params = state.attrs.interactions;
    if (params.models.uses_wada()) state.JKRpropertiesInit(params.wada.material);
}

void interactions::initialize_pairs(Ball_group& state)
{
    validate_storage(state);
    if (state.attrs.interactions.models.uses_wada()) state.JKRreducedInit();
}

void interactions::initialize_generated(Ball_group& state)
{
    initialize_material(state);
    state.setRadii();
    state.setMass();
    initialize_pairs(state);
}

void interactions::initialize_existing(Ball_group& state)
{
    initialize_material(state);
    initialize_pairs(state);
}

void interactions::initialize_forces(Ball_group& state)
{
    const auto models = state.attrs.interactions.models;
    if (models.uses_wada()) {
        state.init_conditions_JKR(); // Also checks direct callers of the Wada initializer.
    } else {
        validate_execution(models, state.attrs.weld);
        validate_storage(state);
        state.init_conditions();
    }
}
