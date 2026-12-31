/**
 * @file initial_forces.cpp
 * @brief Evaluate forces, contact history and diagnostics for a fresh stage.
 * @ingroup decco_interactions
 * @see @ref decco_contact_reference
 */
// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "interactions/pair_interactions.hpp"
#include "interactions/interaction_validation.hpp"
#include "initial_forces.hpp"
#include "ball_group.hpp"

void initial_forces::init_conditions_JKR(Ball_group& state)
{
    if (!state.attrs.interactions.models.uses_wada())
        throw std::logic_error("JKR force initialization requires Wada storage");
    interactions::validate_execution(state.attrs.interactions.models, state.attrs.weld);
    interactions::validate_storage(state);

    for (int i = 0; i < state.attrs.num_particles; ++i)
    {
        state.acc[i] = {0.0,0.0,0.0};
        state.aacc[i] = {0.0,0.0,0.0};
    }

    pair_interactions::accumulate<ContactModel::Wada, true>(state, 0, 1, 0, true);

    // Calc energy:
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) {
        state.KE += .5 * state.m[Ball] * state.vel[Ball].dot(state.vel[Ball]) + .5 * state.moi[Ball] * state.w[Ball].dot(state.w[Ball]);
        state.mom += state.m[Ball] * state.vel[Ball];
        state.ang_mom += state.m[Ball] * state.pos[Ball].cross(state.vel[Ball]) + state.moi[Ball] * state.w[Ball];
    }
}

void initial_forces::init_conditions(Ball_group& state)
{
    if (state.attrs.interactions.models.dry_linear())
        init_conditions<AttractionModel::None>(state);
    else
        init_conditions<AttractionModel::VanDerWaals>(state);
}

template<AttractionModel Attraction>
void initial_forces::init_conditions(Ball_group& state)
{
    if (state.attrs.weld)
    {
        state.init_weld_vectors();
    }

    for (int i = 0; i < state.attrs.num_particles; ++i)
    {
        state.acc[i] = {0.0,0.0,0.0};
        state.aacc[i] = {0.0,0.0,0.0};
    }

    pair_interactions::accumulate<ContactModel::LinearHysteretic, true, Attraction>(
        state, 0, 1, 0, true);

    if (state.attrs.weld)
    {
        state.group_accs_from_monomer(0,false);
    }

    // Calc energy:
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) {
        state.KE += .5 * state.m[Ball] * state.vel[Ball].dot(state.vel[Ball]) + .5 * state.moi[Ball] * state.w[Ball].dot(state.w[Ball]);
        state.mom += state.m[Ball] * state.vel[Ball];
        state.ang_mom += state.m[Ball] * state.pos[Ball].cross(state.vel[Ball]) + state.moi[Ball] * state.w[Ball];
    }

}

template void initial_forces::init_conditions<AttractionModel::None>(Ball_group&);
template void initial_forces::init_conditions<AttractionModel::VanDerWaals>(Ball_group&);
