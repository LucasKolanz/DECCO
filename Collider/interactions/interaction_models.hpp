/**
 * @file interaction_models.hpp
 * @brief Selects contact physics and additional attraction for one simulation.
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

/// Model choices travel together when a group is copied or merged.
struct InteractionModels {
    ContactModel contact_model;
    AttractionModel attraction_model;

    /// Whether this model needs the JKR material and contact history arrays.
    constexpr bool uses_wada() const noexcept { return contact_model == ContactModel::Wada; }

    /// Reject unsupported combinations before allocating or integrating particles.
    void validate() const
    {
        switch (contact_model) {
        case ContactModel::LinearHysteretic:
            if (attraction_model == AttractionModel::VanDerWaals) return;
            throw std::invalid_argument("linearHysteretic currently requires attractionModel=vdw");
        case ContactModel::Wada:
            if (attraction_model == AttractionModel::None) return;
            throw std::invalid_argument("wada requires attractionModel=none");
        }
        throw std::invalid_argument("Unsupported contact model");
    }
};

/// Explicit model pairs for constructing groups without an input file.
namespace interactions {
inline constexpr InteractionModels linear_vdw{ContactModel::LinearHysteretic, AttractionModel::VanDerWaals};
inline constexpr InteractionModels wada{ContactModel::Wada, AttractionModel::None};
}
