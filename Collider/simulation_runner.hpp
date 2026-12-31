/**
 * @file simulation_runner.hpp
 * @brief Advance CPU trajectories and coordinate saving and completion.
 * @ingroup decco_integration
 * @see @ref decco_integration_guide
 * @see @ref decco_execution_guide
 */
#pragma once
class Ball_group;
namespace decco::io { class Writer; }

/// @brief Advance CPU trajectories and coordinate saving and completion.
/// @ingroup decco_integration
namespace simulation_runner {
#ifndef GPU_ENABLE
/**
 * @brief Advance one standalone CPU linear step with the configured attraction.
 * @param[in,out] state Group with prepared pair history and optional rigid state.
 * @param[in] step Diagnostic step number.
 * @param[in] write_step Accumulate energy and collect particle diagnostics on rank zero.
 * @pre All ranks enter with a positive thread count. Prepare legacy buffers before saving.
 * @details This call leaves the simulation clock, frame output and diagnostic resets
 * to the caller. Production trajectories call the specialized linear step directly.
 */
void step(Ball_group& state, int step, bool write_step);

/**
 * @brief Integrate a v2 stage from start_step up to the exclusive steps bound.
 * @param[in,out] state Validated stage with positive save stride.
 * @param[in] writer Borrowed output writer on rank zero, null on other ranks.
 * @details A fresh run saves step zero. A resumed run omits that initial frame.
 * The loop requests the last update even between regular saves. The caller owns completion.
 */
void run_v2(Ball_group& state, decco::io::Writer* writer);
/// Production overload for a job with its physics already selected.
template<class Physics>
void run_v2(Physics, Ball_group& state, decco::io::Writer* writer);

/**
 * @brief Integrate a legacy stage and check completion.
 * @param[in,out] state Initialized stage with recording buffers and positive save stride.
 * @param[in] start_step First update to execute, usually one on a fresh trajectory.
 * @return False for a retryable disconnected aggregate, true on successful completion.
 * @details The upper bound is exclusive. Only regular intervals advance the legacy clock.
 */
bool run(Ball_group& state, unsigned long long start_step = 1);
/// Production overload for a job with its physics already selected.
template<class Physics>
bool run(Physics, Ball_group& state, unsigned long long start_step);
#endif
}
