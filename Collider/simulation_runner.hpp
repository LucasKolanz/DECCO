#pragma once
class Ball_group;

/// CPU run orchestration, progress, recording cadence, and completion checks.
namespace simulation_runner {
#ifndef GPU_ENABLE
/// Run start_step <= Step < attrs.steps using initialized physics and IO state.
/// Requires positive skip/MAXOMPthreads and sufficiently sized output buffers.
/// Returns false for a retryable disconnected aggregate; writes a checkpoint
/// and returns true on success. Existing fatal-exit paths are preserved.
bool run(Ball_group& state, unsigned long long start_step = 1);
#endif
}
