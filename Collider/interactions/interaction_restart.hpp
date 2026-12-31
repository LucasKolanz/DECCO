/**
 * @file interaction_restart.hpp
 * @brief Wire format for the interaction portion of CPU restart checkpoints.
 * @details The enclosing archive owns checksums and binary64 encoding. Both
 * generations stream history in particle and packed pair order without a
 * second copy. A new history layout requires a new interaction version.
 * @ingroup decco_interactions
 */
#pragma once
#include "interaction_parameters.hpp"
#include "interaction_state.hpp"
#include <stdexcept>
#include <string>

namespace interactions::restart {

/// Read the original positional physics row. Input supplies the two calibration
/// parameters absent from V1. Discard retired slots only after parsing them.
template<class Archive>
void read_v1_physics(Archive& ar, InteractionParameters& p, double& gravity, double& density)
{
    auto& l = p.linear;
    bool scale = false;
    double sigma, young, rolling, sliding;
    ar.row("physics", l.loading_stiffness, l.unloading_stiffness, gravity,
           p.vdw.hamaker_constant, p.vdw.min_effective_separation,
           l.sliding_friction, l.rolling_friction, scale, sigma, young,
           l.coefficient_of_restitution, density, rolling, sliding);
}

/// Transfer schema 1, checking stable wire names against the requested
/// configuration before interpreting any model-specific records.
template<class Archive>
void parameters(Archive& ar, InteractionParameters& p)
{
    int version = 1;
    std::string contact, attraction;
    switch (p.models.contact_model) {
    case ContactModel::LinearHysteretic: contact = "linearHysteretic"; break;
    case ContactModel::Wada: contact = "wada"; break;
    default: throw std::runtime_error("Unknown restart contact model");
    }
    switch (p.models.attraction_model) {
    case AttractionModel::VanDerWaals: attraction = "vdw"; break;
    case AttractionModel::None: attraction = "none"; break;
    default: throw std::runtime_error("Unknown restart attraction model");
    }
    auto saved_contact = contact;
    auto saved_attraction = attraction;
    int material = p.wada.material;
    ar.row("interactions", version, saved_contact, saved_attraction, material);
    if (version != 1) throw std::runtime_error("Unsupported interaction restart version");
    if (saved_contact != contact || saved_attraction != attraction ||
        material != p.wada.material || (material != amorphousCarbon && material != quartz))
        throw std::runtime_error("Restart interaction model or material mismatch");

    auto& l = p.linear;
    ar.row("linear", l.coefficient_of_restitution, l.sliding_friction, l.rolling_friction,
           l.max_overlap_fraction, l.stiffness_prefactor, l.loading_stiffness, l.unloading_stiffness);
    ar.row("vdw", p.vdw.hamaker_constant, p.vdw.min_effective_separation);
}

/// Transfer the orientation and material properties without normalizing q.
template<class Archive>
void particle(Archive& ar, WadaState& w, std::size_t i)
{
    ar.row("material", w.q[i], w.nu[i], w.G[i], w.E[i], w.gamma[i], w.density[i]);
}

/// Both models track separation. Wada additionally needs both body-frame
/// directions (including inactive NaNs) and the six reduced pair properties.
template<class Archive>
void pair(Archive& ar, double& distance, WadaState* w, std::size_t i)
{
    ar.row("distance", distance);
    if (w) ar.row("contact", w->n_hats[2*i], w->n_hats[2*i+1], w->a0[i], w->reducedE[i],
                  w->reducedG[i], w->reducedGstar[i], w->reducedR[i], w->reducedGamma[i]);
}
} // namespace interactions::restart
