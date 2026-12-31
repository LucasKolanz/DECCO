/**
 * @file initial_forces.hpp
 * @brief Evaluate forces, contact history and diagnostics for a fresh stage.
 * @ingroup decco_interactions
 * @see @ref decco_contact_reference
 */
#pragma once
#include "interactions/interaction_models.hpp"
class Ball_group;

/// Initial accelerations, contact state, and energy/momentum contributions.
/// Operates on allocated, initialized particles; owns no storage.
/// Accelerations are reset, but KE/PE/mom/ang_mom are accumulated, as before.
/// @ingroup decco_interactions
namespace initial_forces {
/// Initialize linear contact with optional vdW and reduce welded loads when needed.
void init_conditions(Ball_group& state);
template<AttractionModel Attraction>
void init_conditions(Ball_group& state);
/// JKR initialization; requires material/pair arrays and particle orientations.
/// The existing rejection of simultaneous JKR and welding is preserved.
void init_conditions_JKR(Ball_group& state);
}
