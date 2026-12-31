/**
 * @file interaction_validation.cpp
 * @brief Applies interaction requirements at job and stage boundaries.
 * @ingroup decco_interactions
 */
#include "interaction_validation.hpp"
#include "../ball_group.hpp"
#include <cmath>
#include <stdexcept>
#include <string>

namespace {
void nonnegative(double value, const char* key)
{
    if (!std::isfinite(value) || value < 0)
        throw std::invalid_argument(std::string(key) + " must be finite and nonnegative");
}
}

void interactions::validate_execution(InteractionModels models, bool welded, Backend backend)
{
    const auto capabilities = models.capabilities();
    if (welded && !capabilities.welded)
        throw std::invalid_argument("Wada contacts do not support welded groups");
    if (backend == Backend::Gpu) {
        if (!capabilities.gpu)
            throw std::invalid_argument("The selected interaction models require the CPU build");
        if (welded)
            throw std::invalid_argument("Welded groups require the CPU build");
    }
}

void interactions::validate_settings(const Ball_group_attributes& attrs)
{
    const auto& params = attrs.interactions;
    validate_execution(params.models, attrs.weld);
    if (attrs.eta > 0 && params.models.attraction_model == AttractionModel::None)
        throw std::invalid_argument("Positive eta requires a long-range attraction model");

    if (params.models.contact_model == ContactModel::LinearHysteretic) {
        nonnegative(params.linear.sliding_friction, "u_s");
        nonnegative(params.linear.rolling_friction, "u_r");
        nonnegative(params.linear.coefficient_of_restitution, "cor");
        nonnegative(params.linear.stiffness_prefactor, "Scaled kConsts");
        if (!std::isfinite(params.linear.max_overlap_fraction) || params.linear.max_overlap_fraction <= 0)
            throw std::invalid_argument("maxOverlap must be finite and positive");
    }
    if (params.models.uses_wada() && params.wada.material != quartz && params.wada.material != amorphousCarbon)
        throw std::invalid_argument("Unsupported Wada material");

    // Wada retains the historical collapse-speed estimate.
    if (params.models.dry_linear()) return;
    nonnegative(params.vdw.hamaker_constant, "Ha");
    nonnegative(params.vdw.min_effective_separation, "Scaled h_min");
}

void interactions::validate_storage(const Ball_group& state)
{
    const auto& a = state.attrs;
    const long long n = a.num_particles;
    if (!a.allocated || n < 0 || a.num_pairs != n * (n - 1) / 2)
        throw std::logic_error("Interaction setup requires matching base storage");
    if (a.interactions.models.capabilities().wada_state && !state.wada.matches(n, a.num_pairs))
        throw std::logic_error("Missing or inconsistent Wada particle or pair storage");
}

void interactions::validate_wada_timestep(const Ball_group& state)
{
    validate_storage(state);
    const auto& w = state.wada;
    const auto positive = [](double x) { return std::isfinite(x) && x > 0; };
    if (!state.attrs.interactions.models.uses_wada() || !state.attrs.num_pairs ||
        !positive(w.a0[0]) || !positive(w.reducedR[0]) ||
        !positive(w.reducedGamma[0]) || !positive(state.m[0]))
        throw std::invalid_argument("Wada timestep calibration requires an initialized particle pair");
}

void interactions::validate_stage(const Ball_group& state)
{
    validate_settings(state.attrs);
    validate_storage(state);
    const auto& params = state.attrs.interactions;
    if (params.models.contact_model == ContactModel::LinearHysteretic) {
        nonnegative(params.linear.loading_stiffness, "kin");
        nonnegative(params.linear.unloading_stiffness, "kout");
    }
}
