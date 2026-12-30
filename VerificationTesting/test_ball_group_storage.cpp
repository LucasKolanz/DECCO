// Ownership regression tests. Run with ASan/UBSan as well to check destruction,
// repeated cleanup, and replacement for leaks, double frees, and invalid access.
#include "../Collider/ball_group.hpp"
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>

namespace {
void near_impl(double actual, double expected, const char* expression, int line)
{
    if (!std::isfinite(actual) || !(std::abs(actual - expected) < 1e-12)) {
        std::cerr << std::setprecision(17)
                  << "test_ball_group_storage.cpp:" << line << ": " << expression
                  << " actual=" << actual << " expected=" << expected
                  << " difference=" << actual - expected << '\n';
        std::abort();
    }
}
// Preserve the call site in diagnostics even when optimized/inlined by the compiler.
#define near(actual, expected) near_impl((actual), (expected), #actual, __LINE__)

template<class Error, class Function>
void rejects(Function fn)
{
    bool caught = false;
    try { fn(); } catch (const Error&) { caught = true; }
    assert(caught);
}

void initialize(Ball_group& b, double start)
{
    for (int i = 0; i < b.attrs.num_particles; ++i) {
        b.pos[i] = {start + 3 * i, 0, 0};
        b.vel[i] = {i + 1.0, 0, 0};
        b.velh[i] = {i + 2.0, 0, 0};
        b.acc[i] = {i + 3.0, 0, 0};
        b.w[i] = {0, i + 4.0, 0};
        b.wh[i] = {0, i + 5.0, 0};
        b.aacc[i] = {0, i + 6.0, 0};
        b.R[i] = 1;
        b.m[i] = 2;
        b.moi[i] = 0.8;
        b.group[i] = 0;
    }
    for (int a = 1; a < b.attrs.num_particles; ++a)
        for (int c = 0; c < a; ++c)
            b.distances[a * (a - 1) / 2 + c] = 3 * (a - c);
    if (b.attrs.interactions.models.uses_wada()) {
        b.JKRpropertiesInit(quartz);
        b.JKRreducedInit();
    }
}

void attach_writer(Ball_group& b, const std::string& folder, int index)
{
    b.attrs.output_folder = folder + "/";
    b.attrs.data_type = 1;
    b.attrs.skip = 1;
    b.attrs.steps = 2;
    b.init_data(index);
    b.buffers.energy = {11, 12};
    b.buffers.particles = {21, 22, 23};
    b.attrs.num_writes = 1;
}

void copy_and_move(const std::string& folder, bool jkr)
{
    Ball_group source(3, jkr ? interactions::wada : interactions::linear_vdw);
    initialize(source, 0);
    source.attrs.interactions.linear.coefficient_of_restitution = 0.6;
    source.attrs.interactions.wada.material = quartz;
    source.attrs.interactions.vdw.hamaker_constant = 2.5e-12;
    source.attrs.world_rank = 2;
    source.attrs.world_size = 4;
    source.attrs.num_particles_added = 3;
    source.attrs.weld = !jkr;
    if (!jkr) {
        source.allocate_weld_group(1);
        source.rigid.mass[0] = 6;
        source.rigid.offset_body[2] = {3, 2, 1};
    } else {
        source.wada.n_hats[5] = {1, 2, 3};
        source.wada.q[2] = {0.5, {0.5, 0.5, 0.5}};
    }
    attach_writer(source, folder, 0);
    DECCOData* writer = source.data;
    const std::string filename = writer->getFileName();
    Ball_group copy(source);
    assert(copy.attrs.num_pairs == 3 && copy.attrs.num_particles == 3);
    assert(copy.attrs.interactions.linear.coefficient_of_restitution == 0.6);
    assert(copy.attrs.interactions.wada.material == quartz);
    assert(copy.attrs.interactions.vdw.hamaker_constant == 2.5e-12);
    copy.attrs.interactions.vdw.hamaker_constant = 0;
    assert(source.attrs.interactions.vdw.hamaker_constant == 2.5e-12);
    assert(copy.attrs.world_rank == 2 && copy.attrs.world_size == 4);
    assert(copy.data == nullptr && copy.attrs.num_writes == 0);
    assert(copy.buffers.particles.empty() && copy.buffers.energy.empty());
    assert(copy.pos != source.pos && copy.distances != source.distances);
    assert(copy.R != source.R && copy.group != source.group);
    near(copy.pos[2].x, 6);
    near(copy.velh[1].x, 3);
    near(copy.aacc[2].y, 8);
    near(copy.distances[1], 6);
    copy.pos[2].x = 99;
    copy.group[2] = 7;
    copy.distances[1] = 88;
    near(source.pos[2].x, 6);
    near(source.distances[1], 6);
    assert(source.group[2] == 0);
    if (jkr) {
        assert(copy.wada.nu.data() != source.wada.nu.data() && copy.wada.q.data() != source.wada.q.data());
        assert(copy.wada.n_hats.data() != source.wada.n_hats.data() && copy.wada.reducedE.data() != source.wada.reducedE.data());
        near(copy.wada.n_hats[5].y, 2);
        near(copy.wada.q[2].w, 0.5);
        near(copy.wada.reducedR[2], 0.5);
        copy.wada.n_hats[5].y = 99;
        copy.wada.reducedR[2] = 99;
        near(source.wada.n_hats[5].y, 2);
        near(source.wada.reducedR[2], 0.5);
    } else {
        copy.rigid.mass[0] = 99;
        copy.rigid.offset_body[2].x = 99;
        near(source.rigid.mass[0], 6);
        near(source.rigid.offset_body[2].x, 3);
    }
    // Reinitializing/destroying a copied writer must not invalidate the source.
    attach_writer(copy, folder, 1);
    assert(copy.data != source.data);
    copy.freeMemory();
    assert(source.data == writer && source.data->getFileName() == filename);

    Ball_group assigned(1, jkr ? interactions::linear_vdw : interactions::wada);
    attach_writer(assigned, folder, 2);
    assigned = source; // Releases differently sized/modelled storage and writer.
    assert(assigned.attrs.num_particles == 3 && assigned.attrs.num_pairs == 3);
    assert(assigned.attrs.interactions.models.uses_wada() == jkr && assigned.data == nullptr);
    assert(assigned.pos != source.pos);
    assigned = assigned;
    near(assigned.pos[2].x, 6);
    assigned = std::move(assigned);
    near(assigned.pos[2].x, 6);
    source.freeMemory();
    near(assigned.vel[2].x, 3); // Source may be destroyed first.

    attach_writer(assigned, folder, 3);
    auto* positions = assigned.pos;
    auto* moved_writer = assigned.data;
    const auto* orientations = assigned.wada.q.data();
    Ball_group moved(std::move(assigned));
    assert(assigned.wada.matches(0, 0));
    if (jkr) assert(moved.wada.q.data() == orientations);
    assert(moved.pos == positions && moved.data == moved_writer);
    assert(moved.attrs.num_writes == 1 && moved.buffers.particles.size() == 3);
    assert(assigned.pos == nullptr && assigned.data == nullptr);
    assert(!assigned.attrs.allocated && assigned.attrs.num_pairs == 0);
    assigned.freeMemory();
    assigned.freeMemory();
    Ball_group replacement(4, jkr ? interactions::linear_vdw : interactions::wada);
    replacement = std::move(moved);
    assert(moved.wada.matches(0, 0));
    if (jkr) {
        assert(replacement.wada.matches(3, 3));
        assert(replacement.wada.q.data() == orientations);
    } else {
        assert(replacement.wada.matches(0, 0));
    }
    assert(replacement.pos == positions && replacement.data == moved_writer);
    assert(moved.pos == nullptr && moved.attrs.num_particles == 0);
    near(replacement.buffers.energy[1], 12);
    // Test assignment from an empty group, then reuse after explicit cleanup.
    replacement = Ball_group{};
    assert(replacement.pos == nullptr && replacement.data == nullptr);
    replacement.allocate_group(2);
    assert(replacement.attrs.num_pairs == 1);
    replacement.freeMemory();
    replacement.freeMemory();
    // All remaining objects are cleaned automatically on leaving this scope.
}

void merging(bool jkr)
{
    // These cases previously read 1 or 2 doubles from distance arrays of length
    // 0 or 1; sanitizer builds must run both singleton and two-particle merges.
    const auto models = jkr ? interactions::wada : interactions::linear_vdw;
    Ball_group one(1, models), two(2, models), joined(3, models);
    initialize(one, 0);
    initialize(two, 3);
    joined.attrs.initial_radius = 123;
    joined.merge_ball_group(one, false);
    joined.merge_ball_group(two, false);
    assert(joined.attrs.num_particles_added == 3);
    near(joined.distances[0], 3);
    near(joined.distances[1], 6);
    near(joined.distances[2], 3);
    near(joined.attrs.m_total, 6);
    near(joined.attrs.initial_radius, 123);

    Ball_group target(2, models), projectile(3, models), destination(5, models);
    initialize(target, 0);
    initialize(projectile, 6);
    // Use history values distinct from geometry to test triangular remapping.
    target.distances[0] = 40;
    projectile.distances[0] = 50;
    projectile.distances[1] = 60;
    projectile.distances[2] = 70;
    for (int i = 0; i < 3; ++i) projectile.group[i] = 7;
    if (jkr) {
        projectile.wada.q[2] = {0.5, {0.5, 0.5, 0.5}};
        projectile.wada.n_hats[5] = {1, 2, 3};
        projectile.wada.reducedE[2] = 456;
        // Distinguish both normals of each incoming pair and stale cross slots.
        for (int i = 0; i < 6; ++i) projectile.wada.n_hats[i].x = 10 + i;
        for (auto& normal : destination.wada.n_hats) normal.x = 99;
        target.wada.n_hats[1].x = 42;
        destination.wada.reducedE[1] = 99;
    }
    destination.merge_ball_group(target);
    destination.merge_ball_group(projectile);
    const double expected[] = {40, 6, 3, 9, 6, 50, 12, 9, 60, 70};
    for (int i = 0; i < 10; ++i) near(destination.distances[i], expected[i]);
    assert(destination.group[0] == 0 && destination.group[4] == 7);
    near(destination.attrs.m_total, 10);
    // getRadius() currently measures to monomer centers for multi-particle
    // aggregates: positions 0,3,6,9,12 have COM=6 and maximum distance=6.
    near(destination.attrs.initial_radius, 6);
    if (jkr) {
        near(destination.wada.q[4].w, 0.5);
        near(destination.wada.n_hats[19].z, 3);
        near(destination.wada.n_hats[1].x, 42);
        const int incoming[] = {5, 8, 9};
        for (int i = 0; i < 3; ++i) {
            near(destination.wada.n_hats[2 * incoming[i]].x, 10 + 2*i);
            near(destination.wada.n_hats[2 * incoming[i] + 1].x, 11 + 2*i);
        }
        for (int i : {1, 2, 3, 4, 6, 7}) {
            near(destination.wada.n_hats[2*i].x, 0);
            near(destination.wada.n_hats[2*i + 1].x, 0);
        }
        near(destination.wada.reducedE[9], 456);
        near(destination.wada.reducedE[1], 0); // New cross pair, before reduction.
        destination.JKRreducedInit();
        near(destination.wada.reducedR[1], 0.5);
        assert(destination.wada.reducedE[1] > 0);
    }
    target.freeMemory();
    projectile.freeMemory();
    near(destination.pos[4].x, 12);
    rejects<std::out_of_range>([&] { destination.merge_ball_group(one); });
    near(destination.distances[9], 70);
    assert(destination.attrs.num_particles_added == 5);
    rejects<std::invalid_argument>([&] { one.merge_ball_group(one); });
    Ball_group empty;
    destination.merge_ball_group(empty);
}

void repeated_growth(const std::string& folder, bool welded,
                     InteractionModels models = interactions::linear_vdw,
                     materials material = amorphousCarbon)
{
    Ball_group target(2, models);
    initialize(target, 0);
    if (models.uses_wada()) {
        target.attrs.interactions.wada.material = material;
        target.JKRpropertiesInit(material);
        target.JKRreducedInit();
    }
    target.attrs.typeSim = BCCA;
    target.attrs.symmetric = true;
    target.attrs.weld = welded;
    target.attrs.v_custom = 1;
    target.attrs.impactParameter = 0;
    target.attrs.G = 0;
    target.attrs.interactions.vdw.hamaker_constant = 0;
    target.attrs.interactions.linear.sliding_friction = 0;
    target.attrs.interactions.linear.rolling_friction = 0;
    target.attrs.interactions.vdw.min_effective_separation = 0.1;
    target.attrs.interactions.linear.stiffness_prefactor = 100;
    target.attrs.interactions.linear.max_overlap_fraction = 0.1;
    target.attrs.interactions.linear.coefficient_of_restitution = 0.4;
    target.attrs.fourThirdsPiRho = 2;
    target.attrs.simTimeSeconds = 1;
    target.attrs.timeResolution = 0.1;
    target.attrs.OMPthreads = 1;
    target.calc_helpfuls();
    target.zeroVel();
    target.zeroAngVel();
    if (welded) {
        target.allocate_weld_group(1);
        target.init_weld_vectors();
    }
    // Exercise the production expression; temporary projectiles and the old
    // target must be released without invalidating the returned aggregate.
    for (int n : {4, 8}) {
        attach_writer(target, folder, n);
        target = target.add_projectile(BCCA);
        assert(target.attrs.num_particles == n);
        assert(target.attrs.num_pairs == n * (n - 1) / 2);
        assert(target.attrs.num_particles_added == n);
        assert(target.attrs.allocated && target.data == nullptr);
        near(target.getMass(), 2.0 * n);
        const auto& params = target.attrs.interactions;
        assert(params.models.contact_model == models.contact_model);
        assert(params.models.attraction_model == models.attraction_model);
        if (models.uses_wada()) {
            assert(params.wada.material == material);
            const auto& w = target.wada;
            assert(w.matches(n, n * (n - 1) / 2));
            for (int i = 0; i < n; ++i) {
                near(w.density[i], material == quartz ? 2.6 : 2.7);
                near(w.nu[i], material == quartz ? 0.17 : 0.2);
            }
            // Includes old, incoming and newly formed cross-aggregate pairs.
            for (int i = 0; i < target.attrs.num_pairs; ++i) {
                near(w.reducedR[i], 0.5);
                near(w.reducedGamma[i], 50.0);
                assert(std::isfinite(w.a0[i]) && w.a0[i] > 0);
            }
        } else {
            assert(target.wada.matches(0, 0));
        }
        for (int i = 0; i < n; ++i) assert(std::isfinite(target.pos[i].x));
        if (welded) {
            assert(target.rigid.mass.size() == static_cast<std::size_t>(n / 2));
            assert(target.rigid.offset_body.size() == static_cast<std::size_t>(n));
            break; // One welded append; later welded group-label policy is separate.
        }
    }
}

void allocation_guards()
{
    Ball_group b(2, interactions::wada);
    assert(b.attrs.interactions.models.uses_wada() && b.wada.matches(2, 1));
    b.wada.reducedR[0] = 12;
    auto* q = b.wada.q.data();
    b.allocate_group_JKR(2);
    assert(b.wada.q.data() == q);
    near(b.wada.reducedR[0], 12);
    rejects<std::logic_error>([&] { b.allocate_group(3); });
    rejects<std::logic_error>([&] { b.allocate_group_JKR(3); });
    assert(b.attrs.num_particles == 2 && b.wada.q.data() == q);
    rejects<std::invalid_argument>([] {
        Ball_group invalid(2, {ContactModel::Wada, AttractionModel::VanDerWaals});
    });
    rejects<std::invalid_argument>([] { Ball_group invalid(-1, interactions::linear_vdw); });
    rejects<std::length_error>([] { Ball_group invalid(std::numeric_limits<int>::max(), interactions::linear_vdw); });
    Ball_group no_jkr(1, interactions::linear_vdw), destination(2, interactions::wada);
    rejects<std::logic_error>([&] { destination.merge_ball_group(no_jkr); });
    assert(destination.attrs.num_particles_added == 0);
    assert(no_jkr.wada.matches(0, 0));
    Ball_group malformed(2, interactions::wada);
    malformed.wada.n_hats.pop_back();
    rejects<std::logic_error>([&] { destination.merge_ball_group(malformed); });
    assert(destination.attrs.num_particles_added == 0);
    rejects<std::logic_error>([&] { malformed.allocate_group_JKR(2); });
    // Cleanup follows storage ownership even if the selected model changed.
    b.attrs.interactions.models = interactions::linear_vdw;
    b.freeMemory();
    assert(b.wada.matches(0, 0));
    assert(!b.attrs.allocated && b.attrs.num_particles == 0);
    b.allocate_group(1);
    b.allocate_group_JKR(1);
    assert(b.attrs.interactions.models.uses_wada() && b.attrs.num_pairs == 0);
    assert(b.wada.matches(1, 0) && b.wada.n_hats.empty());
    Ball_group zero(0, interactions::wada);
    Ball_group zero_copy(zero);
    zero_copy.freeMemory();
}
} // namespace

int main(int argc, char** argv)
{
    assert(argc == 2);
    for (bool jkr : {false, true}) {
        copy_and_move(argv[1], jkr);
        merging(jkr);
    }
    allocation_guards();
    repeated_growth(argv[1], false);
    repeated_growth(argv[1], true);
    for (auto material : {amorphousCarbon, quartz})
        repeated_growth(argv[1], false, interactions::wada, material);
    std::cout << "Ball-group ownership, copying, moving, merging, and cleanup checks passed.\n";
}
