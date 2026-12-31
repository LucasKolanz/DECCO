/**
 * @file potential_energy.hpp
 * @brief Estimate noncontact energies for collision setup.
 * @ingroup decco_interactions
 * @see @ref decco_contact_reference
 */
#pragma once
class Ball_group;
struct Ball_group_attributes;

/// Legacy aggregate energy helpers. Owns no state; preserves existing formulas.
/// These are not replacements for energy accumulation in the force routines.
/// @ingroup decco_interactions
namespace potential_energy {
/// Return VDW energy over all particle pairs without changing stored PE.
/// Dry linear returns zero. Otherwise overlaps use h_min and separated gaps are
/// unclamped. Exact touching gives a singular zero gap in this estimator.
double calc_noncontact_PE(Ball_group& state);
/// Existing effective-sphere estimate used in eta-based collision speed setup.
/// Dry linear returns zero. For attraction, supply valid masses and radii.
/// The gap equals the sum of the effective radii. Both maximum-radius caches refresh.
double calc_group_noncontact_PE(const Ball_group_attributes& attrs,
                              Ball_group& projectile, Ball_group& target);
}
