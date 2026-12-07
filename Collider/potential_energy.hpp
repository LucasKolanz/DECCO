#pragma once
class Ball_group;
struct Ball_group_attributes;

/// Legacy aggregate energy helpers. Owns no state; preserves existing formulas.
/// These are not replacements for energy accumulation in the force routines.
namespace potential_energy {
/// Replace PE with VDW plus the existing kin*overlap^2/4 elastic contribution.
void updatePE(Ball_group& state);
/// Return VDW energy over all particle pairs without changing stored PE.
/// Includes overlapping pairs using h_min; separated gaps are not clamped.
double calc_noncontact_PE(Ball_group& state);
/// Existing effective-sphere estimate used in eta-based collision speed setup.
/// Requires valid aggregate masses/radii; preserves the current radius-based gap.
double calc_group_noncontact_PE(const Ball_group_attributes& attrs,
                              Ball_group& projectile, Ball_group& target);
}
