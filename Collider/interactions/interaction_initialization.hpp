/**
 * @file interaction_initialization.hpp
 * @brief Prepares fresh contact state. Restart archives restore their own history.
 * @ingroup decco_interactions
 */
#pragma once
class Ball_group;

namespace interactions {
/// Allocate model-specific storage after base particle allocation.
void allocate_storage(Ball_group& state);
/// Set material properties before computing masses from radii.
void initialize_material(Ball_group& state);
/// Derive pair properties after radii and material properties are available.
void initialize_pairs(Ball_group& state);
/// Sample radii and assign masses once for a newly generated group.
void initialize_generated(Ball_group& state);
/// Populate material and pair data without replacing loaded masses or radii.
void initialize_existing(Ball_group& state);
/// Select the initial force calculation after placement, before time integration.
void initialize_forces(Ball_group& state);
}
