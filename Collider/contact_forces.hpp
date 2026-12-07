#pragma once
class Ball_group;

/// CPU spring/VDW pair forces during time integration; owns no state.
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
