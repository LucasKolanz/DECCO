// CPU force-stage fixtures; no simulation files or trajectories.
#include "../Collider/ball_group.hpp"
#include "../Collider/contact_forces.hpp"
#include "../Collider/interactions/pair_interactions.hpp"
#include "../Collider/initial_forces.hpp"
#include "../Collider/interactions/linear_hysteretic.hpp"
#include "../Collider/interactions/van_der_waals.hpp"
#include "../Collider/simulation_runner.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <utility>
#include <vector>

namespace {
void near(double actual, double expected)
{
    assert(std::isfinite(actual));
    assert(std::abs(actual-expected) <= 1e-12*std::max(1.0, std::abs(expected)));
}
void near(const vec3& actual, const vec3& expected)
{
    for (int k = 0; k < 3; ++k) near(actual[k], expected[k]);
}
void device_parameters()
{
    Ball_group_attributes a;
    a.interactions.linear.loading_stiffness = 8;
    a.interactions.linear.unloading_stiffness = 4;
    a.interactions.vdw.hamaker_constant = 0.25;
    a.interactions.linear.sliding_friction = 0.1;
    a.interactions.linear.rolling_friction = 1e-5;
    a.interactions.vdw.min_effective_separation = 1e-6;
    a.dt = 1e-10;
    a.num_particles = 4;
    a.num_pairs = 6;
    const auto device = make_device_attributes(a);
    assert(device.sliding_friction == a.interactions.linear.sliding_friction);
    assert(device.rolling_friction == a.interactions.linear.rolling_friction);
    assert(device.loading_stiffness == a.interactions.linear.loading_stiffness);
    assert(device.unloading_stiffness == a.interactions.linear.unloading_stiffness);
    assert(device.hamaker_constant == a.interactions.vdw.hamaker_constant);
    assert(device.min_effective_separation == a.interactions.vdw.min_effective_separation);
    assert(device.dt == a.dt);
    assert(device.num_particles == 4);
    assert(device.num_pairs == 6);
    a.interactions.linear.rolling_friction = 0;
    const auto sliding_only = make_device_attributes(a);
    assert(sliding_only.rolling_friction == 0 && sliding_only.sliding_friction == a.interactions.linear.sliding_friction);
}

void setup(Ball_group& b)
{
    b.attrs.weld = false;
    b.attrs.OMPthreads = 1;
    b.attrs.dt = 0;
    b.attrs.interactions.linear.loading_stiffness = 8;
    b.attrs.interactions.linear.unloading_stiffness = 4;
    b.attrs.G = 0;
    b.attrs.interactions.vdw.hamaker_constant = 0;
    b.attrs.interactions.linear.sliding_friction = 0;
    b.attrs.interactions.linear.rolling_friction = 0;
    b.attrs.interactions.vdw.min_effective_separation = 1;
    b.PE = 5;
    b.KE = 10;
    b.mom = {1,2,3};
    b.ang_mom = {4,5,6};
    b.attrs.num_writes = 7;
    b.buffers.particles.assign(12, -99);
    for (int i = 0; i < b.attrs.num_particles; ++i) {
        b.R[i] = b.m[i] = 1;
        b.moi[i] = 0.4;
        b.group[i] = i;
        b.pos[i] = {1.5*i,0,0};
        b.vel[i] = b.w[i] = b.acc[i] = b.aacc[i] = {0,0,0};
        b.velh[i] = b.wh[i] = {99,99,99};
    }
    for (int e = 0; e < b.attrs.num_pairs; ++e) b.distances[e] = 99;
}
void dry_contacts()
{
    Ball_group b(2, interactions::linear_none);
    setup(b);
    b.attrs.OMPthreads = 2;
    b.attrs.interactions.vdw = {10, 0};
    b.pos[1].x = 3;
    initial_forces::init_conditions(b);
    near(b.acc[0], {0,0,0});
    near(b.PE, 5);
    near(b.distances[0], 3);
    b.pos[1].x = 2;
    contact_forces::accumulate(b, true, 0, 1);
    near(b.acc[1], {0,0,0});
    near(b.PE, 5);
    near(b.distances[0], 2);
    b.pos[1].x = 1.5;
    contact_forces::accumulate(b, true, 0, 1);
    near(b.acc[0], {-2,0,0});
    near(b.acc[1], {2,0,0});
    near(b.PE, 6);
    b.pos[1].x = 1.75;
    contact_forces::accumulate(b, false, 0, 1);
    near(b.acc[1], {2.5,0,0});
    near(b.PE, 6);
    b.attrs.weld = true;
    b.group[1] = b.group[0];
    contact_forces::accumulate(b, true, 0, 1);
    near(b.acc[1], {2.5,0,0});
    near(b.PE, 6);
    b.freeMemory();
}

void recording_unchanged(const Ball_group& b)
{
    near(b.KE, 10);
    near(b.mom, {1,2,3});
    near(b.ang_mom, {4,5,6});
    assert(b.attrs.num_writes == 7);
    assert(std::all_of(b.buffers.particles.begin(), b.buffers.particles.end(), [](double v){return v == -99;}));
}

void loading_and_unloading()
{
    for (double old_distance : {1.6,1.4,1.5}) {
        for (bool write : {false,true}) {
            Ball_group b(2, interactions::linear_vdw);
            setup(b);
            b.attrs.OMPthreads = 2; // Seeded values must survive the reductions once.
            b.m[0] = 2;
            b.m[1] = 3;
            b.distances[0] = old_distance;
            b.acc[0] = {1,2,3};
            b.acc[1] = {-4,5,6};
            contact_forces::accumulate(b, write, 0, 1);
            // Overlap .5: loading force=2, unloading (including equality)=1.
            const double force = old_distance > 1.5 ? 2 : 1;
            near(b.acc[0], {1-force/2,2,3});
            near(b.acc[1], {-4+force/3,5,6});
            near(b.aacc[0], {0,0,0});
            near(b.aacc[1], {0,0,0});
            near(b.PE, 5 + (write ? force/2 : 0));
            near(b.distances[0], 1.5);
            near(b.pos[1], {1.5,0,0});
            near(b.vel[0], {0,0,0});
            near(b.velh[0], {99,99,99});
            recording_unchanged(b);
            b.freeMemory();
        }
    }
}

void unequal_contact()
{
    using namespace interactions::linear_hysteretic;
    LinearHystereticParameters p;
    p.sliding_friction = 0.25;
    p.rolling_friction = 0.1;
    // Arms +0.8 and -1.6. The original slip convention gives 1.2 - 0.8.
    // Sliding contributes +0.6 and +1.2 in z, rolling adds +/-0.36.
    const auto c = evaluate(p, 10, {2.4,0,0}, 2.4, 0.6, 1, 2,
                            {0,0,0}, {0,1.2,0}, {0,0,0}, {0,0,1});
    near(c.force_a, {-3,0.75,0});
    near(c.torque_a, {0,0,0.96});
    near(c.torque_b, {0,0,0.84});
    near(potential(10, 0.6), 1.8);
}

void axial_spin()
{
    // Relative spin parallel to the line of centers has no rolling direction.
    for (bool initial : {false, true}) {
        Ball_group b(2, interactions::linear_vdw);
        setup(b);
        b.attrs.interactions.linear.rolling_friction = 0.2;
        b.attrs.interactions.linear.sliding_friction = 0.3;
        b.w[1] = {2,0,0};
        if (initial) initial_forces::init_conditions(b);
        else contact_forces::accumulate(b, true, 0, 1);
        near(b.acc[0], {-2,0,0});
        near(b.acc[1], {2,0,0});
        near(b.aacc[0], {0,0,0});
        near(b.aacc[1], {0,0,0});
    }
}

void friction()
{
    Ball_group b(2, interactions::linear_vdw);
    setup(b);
    b.m[0] = 2;
    b.m[1] = 3;
    b.moi[0] = 0.8;
    b.moi[1] = 1.2;
    b.attrs.interactions.linear.sliding_friction = 0.3;
    b.attrs.interactions.linear.rolling_friction = 0.2;
    b.vel[0] = {0,3,0};
    b.w[1] = {0,0,2};
    contact_forces::accumulate(b, true, 0, 1);
    // Spring=2, sliding=.6. Slide torque is -.45 on each sphere;
    // rolling adds +.3 on sphere 0 and -.3 on sphere 1.
    near(b.acc[0], {-1,-0.3,0});
    near(b.acc[1], {2.0/3,0.2,0});
    near(b.aacc[0], {0,0,-0.15/0.8});
    near(b.aacc[1], {0,0,-0.75/1.2});
    near(b.m[0]*b.acc[0] + b.m[1]*b.acc[1], {0,0,0});
    near(b.pos[0].cross(b.m[0]*b.acc[0]) + b.pos[1].cross(b.m[1]*b.acc[1])
         + b.moi[0]*b.aacc[0] + b.moi[1]*b.aacc[1], {0,0,0});
    near(b.vel[0], {0,3,0});
    near(b.w[1], {0,0,2});
    recording_unchanged(b);
    b.freeMemory();
}

void unequal_sphere_attraction()
{
    // For radii 1 and 2 at center distance 4 the denominators are 7 and 15.
    // The caller owns the gap policy, even if h is smaller than h_min.
    for (double ha : {0.0, 6.0}) {
        const VanDerWaalsParameters p{ha, 2.0};
        const double force = (ha / 6) * 2048.0 / 11025.0;
        const double energy = -(ha / 6) * (4.0/7 + 4.0/15 + std::log(7.0/15));
        for (double a : {1.0, 2.0}) {
            const double b = 3.0 - a;
            near(interactions::vdw::initial_force(p, a, b, 1.0), force);
            near(interactions::vdw::step_force(p, a, b, 1.0), force);
            near(interactions::vdw::potential(p, a, b, 1.0), energy);
        }
    }
}

void attraction_and_contact()
{
    for (double distance : {3.0,2.25,2.0,1.5}) {
        Ball_group b(2, interactions::linear_vdw);
        setup(b);
        b.pos[1] = {distance,0,0};
        b.attrs.interactions.vdw.hamaker_constant = 6;
        b.attrs.G = 9; // Gravity is disabled in this existing force stage.
        contact_forces::accumulate(b, true, 0, 1);
        // Gap is 1 or clamped to h_min=1, including exact touching.
        const double force = 64.0/675 - (distance < 2 ? 2 : 0);
        const double potential = -(2.0/5 + 2.0/9 + std::log(5.0/9));
        near(b.acc[0], {force,0,0});
        near(b.acc[1], {-force,0,0});
        near(b.PE, 5 + potential + (distance < 2 ? 1 : 0));
        near(b.distances[0], distance);
        b.freeMemory();
    }
}

void welded_pair_filter()
{
    for (bool same_group : {false,true}) {
        Ball_group b(2, interactions::linear_vdw);
        setup(b);
        b.attrs.weld = true;
        b.group[1] = same_group ? 0 : 1;
        contact_forces::accumulate(b, true, 0, 1);
        near(b.acc[0], {same_group ? 0.0 : -2.0,0,0});
        near(b.acc[1], {same_group ? 0.0 : 2.0,0,0});
        near(b.PE, same_group ? 5 : 6);
        near(b.distances[0], same_group ? 99 : 1.5);
        b.freeMemory();
    }
}

void packed_traversal()
{
    // Use a nested-loop reference independent of the packed row arithmetic.
    for (int n : {0, 1, 2, 3, 5, 16, 31, 100}) {
        std::vector<std::pair<int,int>> expected;
        for (int a = 1; a < n; ++a)
            for (int b = 0; b < a; ++b) expected.emplace_back(a,b);
        for (int ranks : {1, 2, 3, 7, 32}) {
            for (int workers : {1, 2, 5, 13}) {
                std::size_t visited = 0;
                for (int rank = 0; rank < ranks; ++rank) {
                    int next = rank;
                    for (int worker = 0; worker < workers; ++worker) {
                        pair_interactions::for_each(n, rank, ranks, worker, workers,
                            [&](int a, int b, int e) {
                                assert(e == next);
                                assert(expected.at(e) == std::make_pair(a,b));
                                next += ranks;
                                ++visited;
                            });
                    }
                }
                assert(visited == expected.size());
            }
        }
    }
    // Sample both sides of the last row boundary without allocating pair arrays.
    constexpr int n = 46341;
    constexpr int count = 1073720970;
    for (int e : {count - n, count - n + 1, count - 1}) {
        int hits = 0;
        pair_interactions::for_each(n, 0, 1, e, count, [&](int a, int b, int index) {
            assert(index == e);
            assert(a == (e == count - n ? n - 2 : n - 1));
            assert(b == (e == count - n ? n - 3 : e - (count - n + 1)));
            ++hits;
        });
        assert(hits == 1);
    }
}

void wada_pair_ownership()
{
    Ball_group b(4, interactions::wada);
    setup(b);
    b.attrs.interactions.models = interactions::wada;
    b.JKRpropertiesInit(quartz);
    b.JKRreducedInit();
    for (int i = 0; i < 4; ++i) b.pos[i] = {3.0*i,0,0};
    initial_forces::init_conditions_JKR(b);
    for (int e = 0; e < 6; ++e) {
        near(b.distances[e], 99);
        assert(std::isnan(b.wada.n_hats[2*e].x));
        b.wada.n_hats[2*e] = {-1,0,0};
        b.wada.n_hats[2*e+1] = {1,0,0};
    }
    // Rank 1 owns slots 1 and 4. Only these separated contacts may be cleared.
    pair_interactions::accumulate<ContactModel::Wada, false>(b, 1, 3, 1, false);
    for (int e = 0; e < 6; ++e) {
        const bool owned = (e == 1 || e == 4);
        near(b.distances[e], owned ? 6 : 99);
        assert(std::isnan(b.wada.n_hats[2*e].x) == owned);
        assert(std::isnan(b.wada.n_hats[2*e+1].x) == owned);
    }
}

void partition_and_thread_reduction()
{
    Ball_group serial(4, interactions::linear_vdw);
    setup(serial);
    serial.PE = 0;
    contact_forces::accumulate(serial, true, 0, 1);
    near(serial.acc[0], {-2,0,0});
    near(serial.acc[1], {0,0,0});
    near(serial.acc[2], {0,0,0});
    near(serial.acc[3], {2,0,0});
    near(serial.PE, 3);
    for (int partitions : {1,2,8}) {
        std::array<vec3,4> acc{}, aacc{};
        double energy = 0;
        for (int rank = 0; rank < partitions; ++rank) {
            Ball_group part(4, interactions::linear_vdw);
            setup(part);
            part.PE = 0;
            part.attrs.OMPthreads = 2;
            // Emulates rank-local work only: no MPI routines are invoked here.
            contact_forces::accumulate(part, true, rank, partitions);
            for (int i = 0; i < 4; ++i) {
                acc[i] += part.acc[i];
                aacc[i] += part.aacc[i];
            }
            energy += part.PE;
            for (int e = 0; e < part.attrs.num_pairs; ++e)
                near(part.distances[e], e % partitions == rank ? serial.distances[e] : 99);
            part.freeMemory();
        }
        for (int i = 0; i < 4; ++i) {
            near(acc[i], serial.acc[i]);
            near(aacc[i], serial.aacc[i]);
        }
        near(energy, serial.PE);
    }
    serial.freeMemory();
}

void wrapper_and_single_particle()
{
    Ball_group b(2, interactions::linear_vdw);
    setup(b);
    b.acc[0] = b.acc[1] = {99,99,99};
    simulation_runner::step(b, 1, false); // dt=0: checks orchestration without moving particles.
    near(b.acc[0], {-2,0,0});
    near(b.acc[1], {2,0,0});
    near(b.pos[1], {1.5,0,0});
    near(b.vel[0], {0,0,0});
    near(b.vel[1], {0,0,0});
    near(b.PE, 5);
    recording_unchanged(b);
    b.freeMemory();

    Ball_group single(1, interactions::linear_vdw);
    setup(single);
    single.acc[0] = {1,2,3};
    contact_forces::accumulate(single, true, 0, 1);
    near(single.acc[0], {1,2,3});
    near(single.PE, 5);
    single.freeMemory();
}
}

int main()
{
    dry_contacts();
    device_parameters();
    loading_and_unloading();
    unequal_contact();
    axial_spin();
    friction();
    unequal_sphere_attraction();
    attraction_and_contact();
    welded_pair_filter();
    packed_traversal();
    wada_pair_ownership();
    partition_and_thread_reduction();
    wrapper_and_single_particle();
    std::cout << "CPU contact force checks passed.\n";
}
