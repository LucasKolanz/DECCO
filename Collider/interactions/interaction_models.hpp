/**
 * @defgroup decco_interactions Particle interactions
 * @ingroup decco_ball_group
 * @see @ref decco_contact_reference
 * @brief Model selection, stage state, pair traversal and contact laws.
 * @details See @ref decco_interaction_guide for the path from input to checkpoint.
 * See @ref decco_force_math for forces, torques and timestep selection.
 * See @ref decco_add_interaction for implementation and verification steps.
 */

/**
 * @file interaction_models.hpp
 * @brief Selects contact physics and additional attraction for one simulation.
 * @ingroup decco_interactions
 */
#pragma once
#include <stdexcept>

/// Normal and tangential laws applied as one contact model.
enum class ContactModel {
    LinearHysteretic, ///< Linear loading and unloading with kinetic friction.
    Wada              ///< JKR normal adhesion and Wada tangential interactions.
};

/// Additional attraction independent of intrinsic contact adhesion.
enum class AttractionModel { None, VanDerWaals };

/// Storage and execution support for a validated pair of models.
struct InteractionCapabilities {
    bool wada_state; ///< Requires per-particle material and pair contact history.
    bool welded; ///< Supports rigid welded groups on CPU.
    bool gpu; ///< Supports the GPU integration path for unwelded particles.
};

/// Model choices travel together when a group is copied or merged.
struct InteractionModels {
    ContactModel contact_model;
    AttractionModel attraction_model;

    /// Whether this model needs the JKR material and contact history arrays.
    constexpr bool uses_wada() const noexcept { return contact_model == ContactModel::Wada; }

    constexpr bool dry_linear() const noexcept
    {
        return contact_model == ContactModel::LinearHysteretic && attraction_model == AttractionModel::None;
    }

    /// Return the requirements for a supported combination, or reject it.
    InteractionCapabilities capabilities() const
    {
        switch (contact_model) {
        case ContactModel::LinearHysteretic:
            if (attraction_model == AttractionModel::VanDerWaals) return {false, true, true};
            if (dry_linear()) return {false, true, false};
            throw std::invalid_argument("Unsupported linear attraction model");
        case ContactModel::Wada:
            if (attraction_model == AttractionModel::None) return {true, false, false};
            throw std::invalid_argument("wada requires attractionModel=none");
        }
        throw std::invalid_argument("Unsupported contact model");
    }

    /// Validate a selection without requiring an execution target.
    void validate() const { (void)capabilities(); }
};

/// Model pairs, typed workflows and interaction kernels.
/// @ingroup decco_interactions
namespace interactions {
inline constexpr InteractionModels linear_vdw{ContactModel::LinearHysteretic, AttractionModel::VanDerWaals};
inline constexpr InteractionModels linear_none{ContactModel::LinearHysteretic, AttractionModel::None};
inline constexpr InteractionModels wada{ContactModel::Wada, AttractionModel::None};
}
