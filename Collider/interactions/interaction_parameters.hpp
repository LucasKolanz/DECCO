/**
 * @file interaction_parameters.hpp
 * @brief Groups scalar model settings and calibrated coefficients for a stage.
 * @details Job defaults come from default_input.json. Negative initializers mark
 * values awaiting configuration. Particle arrays and pair history stay in Ball_group.
 * @ingroup decco_interactions
 */
#pragma once

#include "interaction_models.hpp"

/// Material identifiers retain their numeric values in V1 restart files.
enum materials {
    amorphousCarbon = 0, ///< Select aCarbon_mat for every monomer.
    quartz = 1 ///< Select quartz_mat for every monomer.
};

/// Linear hysteretic normal force and kinetic friction.
struct LinearHystereticParameters {
    double coefficient_of_restitution = -1.0; ///< Dry normal rebound speed divided by approach speed.
    double sliding_friction = -1.0; ///< Sliding friction coefficient [dimensionless].
    double rolling_friction = -1.0; ///< Rolling friction coefficient [dimensionless].
    double max_overlap_fraction = -1.0; ///< Fractional overlap used for stiffness calibration.
    double stiffness_prefactor = -1.0; ///< Scaled kConsts multiplying radius and speed squared [g/cm³].
    double loading_stiffness = -1.0; ///< Current loading stiffness [dyn/cm].
    double unloading_stiffness = -1.0; ///< Current unloading stiffness [dyn/cm].
};

/// JKR normal adhesion and Wada tangential contact parameters.
struct WadaParameters {
    materials material = amorphousCarbon; ///< Material used to populate particle properties.
    static constexpr double critical_rolling_displacement = 2e-8; ///< Rolling limit [cm].
    static constexpr double initial_normal_damping_ratio = 0.0; ///< Initial force evaluation.
    static constexpr double normal_damping_ratio = 0.0132; ///< Force evaluation during integration.
};

/// Additional attraction between particle surfaces.
struct VanDerWaalsParameters {
    double hamaker_constant = -1.0; ///< Hamaker constant [erg].
    double min_effective_separation = -1.0; ///< Input h_min multiplied by scaleBalls [cm].
};

/// Copy all scalar interaction settings with the stage, including inactive models.
struct InteractionParameters {
    InteractionModels models = interactions::linear_vdw; ///< Model selection for an unconfigured group.
    LinearHystereticParameters linear; ///< Spring and friction settings.
    WadaParameters wada; ///< Adhesive contact settings.
    VanDerWaalsParameters vdw; ///< Additional attraction settings.
};
