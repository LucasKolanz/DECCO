/**
 * @file interaction_state.hpp
 * @brief Stores the evolving contact state separately from scalar model settings.
 * @ingroup decco_interactions
 */
#pragma once

#include "../../utilities/rotation.hpp"
#include <cstddef>
#include <vector>

/// Contiguous Wada arrays. Linear groups leave all vectors empty.
/// Shared pair separations remain in Ball_group::distances for both models.
struct WadaState {
    std::vector<vec3> n_hats; ///< Two body-frame contact directions per pair. Inactive contacts can carry NaNs.
    std::vector<double> nu; ///< Per-particle Poisson ratio [dimensionless].
    std::vector<double> G; ///< Per-particle shear modulus [dyn/cm²], distinct from the gravitational constant in attrs.
    std::vector<double> E; ///< Per-particle Young's modulus [dyn/cm²].
    std::vector<double> gamma; ///< Single-surface energy per area [erg/cm²].
    std::vector<double> density; ///< Per-particle material density [g/cm³].
    std::vector<double> a0; ///< Reference contact radius used for stiffness and timestep per pair [cm].
    std::vector<double> reducedE; ///< Reduced Young's modulus per pair [dyn/cm²].
    std::vector<double> reducedG; ///< Reduced shear modulus per pair [dyn/cm²].
    std::vector<double> reducedGstar; ///< Effective shear modulus per pair [dyn/cm²].
    std::vector<double> reducedR; ///< Reduced particle radius per pair [cm].
    std::vector<double> reducedGamma; ///< Combined surface energy per area per pair [erg/cm²].
    std::vector<rotation> q; ///< Particle orientation as a scalar-first unit quaternion.

    /// Check every array against the expected particle and packed pair counts.
    bool matches(std::size_t particles, std::size_t pairs) const noexcept;

private:
    friend class Ball_group;

    /// Allocate a fresh, value-initialized state for validated Ball_group dimensions.
    /// Repeated allocation preserves existing history. Reject inconsistent extents.
    void allocate(std::size_t particles, std::size_t pairs);

    /// Append source particles and remap internal history, clearing new cross pairs.
    /// @pre Both states have matching, validated extents and the source fits at offset.
    void append(const WadaState& source, std::size_t offset);
};
