#pragma once
class Ball_group;
namespace decco::io { class Writer; }

/// CPU run orchestration, progress, recording cadence, and completion checks.
namespace simulation_runner {
#ifndef GPU_ENABLE
/// Standalone linear step. The typed runner selects attraction once per job.
/// This wrapper selects it per call and performs motion prediction, pair forces,
/// MPI reduction, optional welded-group reduction, velocity completion, recording.
/// Requires initialized motion/pair history, positive OMPthreads, and rigid state
/// when welded. Legacy recording requires an initialized buffer. The v2 runner
/// saves arrays directly and uses this step for energy and momentum totals. Increments num_writes only on requested rank-zero recordings; does not
/// advance simTimeElapsed, record energy rows, flush output, or reset diagnostics.
void step(Ball_group& state, int step, bool write_step);
/// Advance a validated v2 stage. All ranks participate. Only rank zero owns
/// the writer. Save step zero on fresh starts and resume at attrs.start_step
/// otherwise. The caller closes the writer and decides stage completion.
void run_v2(Ball_group& state, decco::io::Writer* writer);
/// Production overload for a job with its physics already selected.
template<class Physics>
void run_v2(Physics, Ball_group& state, decco::io::Writer* writer);
/// Run start_step <= Step < attrs.steps using initialized physics and IO state.
/// Requires positive skip/OMPthreads and sufficiently sized output buffers.
/// Returns false for a retryable disconnected aggregate; writes a checkpoint
/// and returns true on success. Existing fatal-exit paths are preserved.
bool run(Ball_group& state, unsigned long long start_step = 1);
/// Production overload for a job with its physics already selected.
template<class Physics>
bool run(Physics, Ball_group& state, unsigned long long start_step);
#endif
}
