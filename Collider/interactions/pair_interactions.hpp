/**
 * @file pair_interactions.hpp
 * @brief Packed CPU pair traversal for initialization and integration.
 * @details Each rank owns indices rank + k * ranks. Workers split that
 * sequence into contiguous blocks. Physics and phase are compile-time choices.
 * @ingroup decco_interactions
 */
#pragma once
#include "../ball_group.hpp"
#include "linear_hysteretic.hpp"
#include "van_der_waals.hpp"
#include "wada_contact.hpp"
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif

/// CPU pair ownership and accumulation for all supported model pairs.
/// @ingroup decco_interactions
namespace pair_interactions {

/// First packed index in row a. Widen before multiplying.
constexpr long long row_start(int a)
{
    return static_cast<long long>(a) * (a - 1) / 2;
}

/// Visit (a,b,e) with a>b and e=row_start(a)+b. Requires valid zero-based
/// rank and worker IDs and the same particle count limits as Ball_group.
/// No pair list is allocated. The caller supplies a statically typed visitor.
template<class Visitor>
inline void for_each(int n, int rank, int ranks, int worker, int workers, Visitor visit)
{
    const auto count = row_start(n);
    if (rank >= count) return;
    const auto local = 1 + (count - 1 - rank) / ranks;
    const auto block = local / workers;
    const auto extra = local % workers;
    const auto length = block + (worker < extra);
    if (!length) return;
    const auto begin = worker * block + (worker < extra ? worker : extra);
    auto e = rank + begin * ranks;
    const auto end = e + length * ranks;

    // Locate the first row once. Subsequent row boundaries are exact integers.
    int a = 1, hi = n;
    while (a + 1 < hi) {
        const int mid = a + (hi - a) / 2;
        if (row_start(mid) <= e) a = mid;
        else hi = mid;
    }
    auto start = row_start(a);
    while (e < end) {
        const auto next = start + a;
        while (e < next && e < end) {
            visit(a, static_cast<int>(e - start), static_cast<int>(e));
            e += ranks;
        }
        start = next;
        ++a;
    }
}

/// Explicit destinations allow OpenMP to supply its private reduction arrays.
struct Output {
    vec3* acc;
    vec3* aacc;
    double& energy;
};

/// Apply one CPU pair. The Wada kernel owns adhesive contact lifetime,
/// including the negative-overlap portion of an existing contact.
template<ContactModel Model, bool Initial,
         AttractionModel Attraction = Model == ContactModel::Wada ? AttractionModel::None : AttractionModel::VanDerWaals>
inline void apply(Ball_group& s, Output out, int a, int b, int e, int step, bool record)
{
    static_assert(Model != ContactModel::Wada || Attraction == AttractionModel::None);
    static_assert(Model == ContactModel::LinearHysteretic || Model == ContactModel::Wada);
    if constexpr (Model == ContactModel::LinearHysteretic) {
        if (s.attrs.weld && s.group[a] == s.group[b]) return;
    }
    const double ra = s.R[a], rb = s.R[b];
    const vec3 ab = s.pos[b] - s.pos[a];
    const double distance = ab.norm();
    const double overlap = ra + rb - distance;

    if constexpr (Model == ContactModel::Wada) {
        const auto c = interactions::wada_contact::evaluate<Initial>(
            s.wada, a, b, e, ab, distance, overlap, s.R, s.m, s.vel, s.w,
            Initial ? 0.0 : s.attrs.dt, step, record, out.energy);
        if (c.active) {
            out.aacc[a] += c.torque_a / s.moi[a];
            out.aacc[b] += c.torque_b / s.moi[b];
        }
        out.acc[a] += c.force_a / s.m[a];
        out.acc[b] += c.force_b / s.m[b];
    } else {
        const auto& linear = s.attrs.interactions.linear;
        const auto& vdw = s.attrs.interactions.vdw;
        double h = 0;
        vec3 attraction{0,0,0};
        if constexpr (Attraction == AttractionModel::VanDerWaals) {
            h = vdw.min_effective_separation;
            if (overlap <= 0) {
                h = std::fabs(overlap);
                if (h < vdw.min_effective_separation) h = vdw.min_effective_separation;
            }
            const double magnitude = Initial ? interactions::vdw::initial_force(vdw, ra, rb, h)
                                             : interactions::vdw::step_force(vdw, ra, rb, h);
            attraction = magnitude * ab.normalized();
        } else if (overlap <= 0) {
            // Keep loading history across separation and recontact.
            s.distances[e] = distance;
            return;
        }
        vec3 force = attraction;
        if (overlap > 0) {
            const double k = Initial ? linear.loading_stiffness
                : interactions::linear_hysteretic::step_stiffness(linear, distance, s.distances[e]);
            const auto c = interactions::linear_hysteretic::evaluate(
                linear, k, ab, distance, overlap, ra, rb, s.vel[a], s.vel[b], s.w[a], s.w[b]);
            if constexpr (Attraction == AttractionModel::None) force = c.force_a;
            else force = c.force_a + attraction;
            out.aacc[a] += c.torque_a / s.moi[a];
            out.aacc[b] += c.torque_b / s.moi[b];
            if (record) {
                const double elastic = interactions::linear_hysteretic::potential(k, overlap);
                if constexpr (Attraction == AttractionModel::None) out.energy += elastic;
                else out.energy += interactions::vdw::potential(vdw, ra, rb, h) + elastic;
            }
        } else if constexpr (Attraction == AttractionModel::VanDerWaals) {
            if constexpr (!Initial) force = attraction + vec3{0,0,0};
            if (record) out.energy += interactions::vdw::potential(vdw, ra, rb, h);
        }
        out.acc[a] += force / s.m[a];
        out.acc[b] -= force / s.m[b];
    }
    // Initial JKR setup sets contact directions only.
    if constexpr (!Initial || Model == ContactModel::LinearHysteretic)
        s.distances[e] = distance;
}

/// @brief Add pair contributions to the supplied stage and update its history.
/// @tparam Model Contact law matching the stage storage.
/// @tparam Initial Select fresh force initialization or time integration.
/// @tparam Attraction Additional attraction enabled for the job.
/// @param[in,out] s Prepared stage with caller-initialized acceleration and energy totals.
/// @param[in] rank Zero-based rank in the pair partition.
/// @param[in] ranks Positive rank count. Initializers pass rank 0 and count 1 on every process.
/// @param[in] step Integration step for contact diagnostics.
/// @param[in] record Request potential energy accumulation.
/// @details Only linear integration splits a rank's slots among OpenMP threads.
/// The caller combines ranks and reduces particle loads to rigid bodies.
/// @see @ref decco_interaction_guide
template<ContactModel Model, bool Initial,
         AttractionModel Attraction = Model == ContactModel::Wada ? AttractionModel::None : AttractionModel::VanDerWaals>
inline void accumulate(Ball_group& s, int rank, int ranks, int step, bool record)
{
    const int n = s.attrs.num_particles;
    if (n < 2) return;
#ifdef _OPENMP
    if constexpr (!Initial && Model == ContactModel::LinearHysteretic) {
        auto* acc = s.acc;
        auto* aacc = s.aacc;
        auto& energy = s.PE;
        const int threads = s.attrs.OMPthreads;
        #pragma omp declare reduction(vec3_sum : vec3 : omp_out += omp_in)
        #pragma omp parallel num_threads(threads) default(none) shared(s,n,rank,ranks,step,record) \
            reduction(vec3_sum:acc[:n],aacc[:n]) reduction(+:energy)
        {
            const Output out{acc, aacc, energy};
            for_each(n, rank, ranks, omp_get_thread_num(), omp_get_num_threads(),
                     [&](int a, int b, int e) { apply<Model, Initial, Attraction>(s, out, a, b, e, step, record); });
        }
        return;
    }
#endif
    const Output out{s.acc, s.aacc, s.PE};
    for_each(n, rank, ranks, 0, 1,
             [&](int a, int b, int e) { apply<Model, Initial, Attraction>(s, out, a, b, e, step, record); });
}

} // namespace pair_interactions
