/**
 * @file interaction_validation.hpp
 * @brief Checks the selected physics before allocation and after calibration.
 * @ingroup decco_interactions
 */
#pragma once
#include "interaction_models.hpp"

struct Ball_group_attributes;
class Ball_group;

namespace interactions {
/// Execution target, independent of the trajectory format.
enum class Backend { Cpu, Gpu };
#ifdef GPU_ENABLE
inline constexpr Backend build_backend = Backend::Gpu;
#else
inline constexpr Backend build_backend = Backend::Cpu;
#endif

/// Reject unsupported model pairs, welded motion and execution targets.
void validate_execution(InteractionModels models, bool welded, Backend backend = build_backend);
/// Check a new job without requiring calibrated stiffnesses or allocated arrays.
void validate_settings(const Ball_group_attributes& attrs);
/// Check the exact extents required by the selected contact model.
void validate_storage(const Ball_group& state);
/// Require the first material pair used by the Wada timestep estimate.
void validate_wada_timestep(const Ball_group& state);
/// Check a configured stage after storage and stiffness calibration are complete.
void validate_stage(const Ball_group& state);
}
