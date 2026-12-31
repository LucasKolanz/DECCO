/**
 * @file contact_forces.hpp
 * @brief Accumulate a rank of linear CPU contacts for standalone callers.
 * @ingroup decco_interactions
 * @see @ref decco_contact_reference
 */
#pragma once
class Ball_group;

/// Standalone CPU linear force wrapper with optional van der Waals attraction.
/// The typed runner calls pair_interactions::accumulate directly.
/// @ingroup decco_interactions
namespace contact_forces {
#ifndef GPU_ENABLE
/// Accumulate monomer accelerations and update pair-distance history.
/// Accumulate PE only when write_step is true; do not reset existing totals.
/// Evaluates this rank's pairs (0 <= world_rank < world_size, world_size > 0).
/// The caller handles MPI reduction, welded-group reduction, motion, and output.
/// Requires initialized particle/group arrays and previous pair distances;
/// attrs.OMPthreads must be positive. Uses full-step vel/w, as before.
void accumulate(Ball_group& state, bool write_step, int world_rank, int world_size);
#endif
}
