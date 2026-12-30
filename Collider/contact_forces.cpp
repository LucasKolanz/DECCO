// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "contact_forces.hpp"
#ifndef GPU_ENABLE
#include "interactions/pair_interactions.hpp"

void contact_forces::accumulate(Ball_group& state, bool write_step,
                                int world_rank, int world_size)
{
    pair_interactions::accumulate<ContactModel::LinearHysteretic, false>(
        state, world_rank, world_size, 0, write_step);
}
#endif
