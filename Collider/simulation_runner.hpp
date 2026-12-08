#pragma once
class Ball_group;

/// CPU run orchestration, progress, recording cadence, and completion checks.
namespace simulation_runner {
#ifndef GPU_ENABLE
/// Advance one ordinary (non-JKR) CPU step: motion prediction, pair forces,
/// MPI reduction, optional welded-group reduction, velocity completion, recording.
/// Requires initialized motion/pair history, positive OMPthreads, and rigid state
/// when welded. Recording requires initialized IO and an available particle-buffer
/// slot. Increments num_writes only on requested rank-zero recordings; does not
/// advance simTimeElapsed, record energy rows, flush output, or reset diagnostics.
void step(Ball_group& state, int step, bool write_step);
/// Run start_step <= Step < attrs.steps using initialized physics and IO state.
/// Requires positive skip/MAXOMPthreads and sufficiently sized output buffers.
/// Returns false for a retryable disconnected aggregate; writes a checkpoint
/// and returns true on success. Existing fatal-exit paths are preserved.
bool run(Ball_group& state, unsigned long long start_step = 1);
#endif
}
