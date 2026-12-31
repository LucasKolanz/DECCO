/**
 * @file contact_forces.cpp
 * @brief Accumulate a rank of linear CPU contacts for standalone callers.
 * @ingroup decco_interactions
 * @see @ref decco_contact_reference
 */
// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "contact_forces.hpp"
#ifndef GPU_ENABLE
#include "interactions/pair_interactions.hpp"

void contact_forces::accumulate(Ball_group& state, bool write_step,
                                int world_rank, int world_size)
{
    if (state.attrs.interactions.models.dry_linear())
        pair_interactions::accumulate<ContactModel::LinearHysteretic, false, AttractionModel::None>(
            state, world_rank, world_size, 0, write_step);
    else
        pair_interactions::accumulate<ContactModel::LinearHysteretic, false>(
            state, world_rank, world_size, 0, write_step);
}
#endif
