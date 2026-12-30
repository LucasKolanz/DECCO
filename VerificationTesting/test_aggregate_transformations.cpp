// Analytic setup transformations; no forces, time integration, or output files.
#include "../Collider/aggregate_transformations.hpp"
#include "../Collider/ball_group.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>

namespace {
const vec3 positions[] = {{0,0,0}, {2,0,0}, {0,4,0}};
const vec3 velocities[] = {{1,0,0}, {0,1,0}, {0,0,1}};

void near(double actual, double expected)
{
    assert(std::isfinite(actual));
    assert(std::abs(actual - expected) <= 1e-12*std::max(1.0, std::abs(expected)));
}

void near(const vec3& actual, const vec3& expected)
{
    for (int k = 0; k < 3; ++k) near(actual[k], expected[k]);
}

void setup(Ball_group& b)
{
    b.attrs.weld = true;
    b.allocate_weld_group(2);
    b.m[0] = b.m[2] = 1;
    b.m[1] = 2;
    b.attrs.m_total = 4; // COM=(1,1,0), distinct from the geometric center.
    b.group[0] = b.group[2] = 0;
    b.group[1] = 1;
    for (int i = 0; i < 3; ++i) {
        b.pos[i] = positions[i];
        b.vel[i] = velocities[i];
        b.w[i] = {0,0,1};
        b.velh[i] = {10,20,30};
        b.wh[i] = {40,50,60};
        b.acc[i] = {70,80,90};
        b.aacc[i] = {-1,-2,-3};
    }
    // These helpers alter particle state only; initialization refreshes caches.
    for (int g = 0; g < 2; ++g) {
        b.rigid.pos[g] = {90,91,92};
        b.rigid.vel[g] = {93,94,95};
        b.rigid.w[g] = {96,97,98};
    }
    b.KE = 10;
    b.PE = 5;
    b.mom = {1,2,3};
    b.ang_mom = {4,5,6};
}

void auxiliary_state_unchanged(const Ball_group& b)
{
    for (int i = 0; i < 3; ++i) {
        near(b.velh[i], {10,20,30});
        near(b.wh[i], {40,50,60});
        near(b.acc[i], {70,80,90});
        near(b.aacc[i], {-1,-2,-3});
        near(b.m[i], i == 1 ? 2 : 1);
        assert(b.group[i] == (i == 1 ? 1 : 0));
    }
    for (int g = 0; g < 2; ++g) {
        near(b.rigid.pos[g], {90,91,92});
        near(b.rigid.vel[g], {93,94,95});
        near(b.rigid.w[g], {96,97,98});
    }
    near(b.attrs.m_total, 4);
    near(b.KE, 10);
    near(b.PE, 5);
    near(b.mom, {1,2,3});
    near(b.ang_mom, {4,5,6});
}

void translation_and_velocity()
{
    Ball_group b(3, interactions::linear_vdw);
    setup(b);
    const Ball_group& view = b; // Preserve the existing const-callable interface.
    view.move({3,-2,1});
    near(b.getCOM(), {4,-1,1});
    for (int i = 0; i < 3; ++i) {
        near(b.pos[i], positions[i] + vec3{3,-2,1});
        near(b.vel[i], velocities[i]);
    }
    view.to_origin();
    near(b.getCOM(), {0,0,0});
    for (int i = 0; i < 3; ++i) near(b.pos[i], positions[i] - vec3{1,1,0});
    near((b.pos[1]-b.pos[0]).norm(), 2);
    near((b.pos[2]-b.pos[0]).norm(), 4);
    aggregate_transformations::move(view, {1,1,0});
    for (int i = 0; i < 3; ++i) near(b.pos[i], positions[i]);

    view.kick({1,-2,3});
    vec3 momentum{0,0,0};
    for (int i = 0; i < 3; ++i) {
        near(b.vel[i], velocities[i] + vec3{1,-2,3});
        near(b.pos[i], positions[i]);
        near(b.w[i], {0,0,1});
        momentum += b.m[i]*b.vel[i];
    }
    near(momentum, {5,-6,13}); // Initial (1,2,1) + M*(1,-2,3).
    view.zeroAngVel();
    for (int i = 0; i < 3; ++i) {
        near(b.w[i], {0,0,0});
        near(b.vel[i], velocities[i] + vec3{1,-2,3});
        b.w[i] = {0,0,1};
    }
    view.zeroVel();
    for (int i = 0; i < 3; ++i) {
        near(b.vel[i], {0,0,0});
        near(b.w[i], {0,0,1});
        near(b.pos[i], positions[i]);
    }
    auxiliary_state_unchanged(b);
    b.freeMemory();
}

void spins()
{
    Ball_group b(3, interactions::linear_vdw);
    setup(b);
    b.spin({0,0,2});
    const vec3 spun[] = {{3,-2,0}, {2,3,0}, {-6,-2,1}};
    for (int i = 0; i < 3; ++i) {
        near(b.vel[i], spun[i]);
        near(b.w[i], {0,0,3});
        near(b.pos[i], positions[i]);
    }
    near(b.getVCOM(), {0.25,0.5,0.25}); // Spin about COM adds no net momentum.
    aggregate_transformations::spin(b, {0,0,-2});
    for (int i = 0; i < 3; ++i) {
        near(b.vel[i], velocities[i]);
        near(b.w[i], {0,0,1});
    }
    // Legacy wspin rotates the selected particles around the entire aggregate COM
    // (1,1,0), not the selected subgroup's COM (0,2,0).
    b.wspin(0, {0,0,2});
    b.wspin(99, {1,2,3}); // An absent group changes nothing.
    for (int i = 0; i < 3; ++i) {
        near(b.vel[i], i == 1 ? velocities[i] : spun[i]);
        near(b.w[i], i == 1 ? vec3{0,0,1} : vec3{0,0,3});
        near(b.pos[i], positions[i]);
    }
    auxiliary_state_unchanged(b);
    b.freeMemory();
}

vec3 quarter_turn(const vec3& v, char axis)
{
    if (axis == 'x') return {v.x,-v.z,v.y};
    if (axis == 'y') return {v.z,v.y,-v.x};
    return {-v.y,v.x,v.z};
}

void rotations()
{
    for (char axis : {'x','y','z'}) {
        Ball_group b(3, interactions::linear_vdw);
        setup(b);
        b.rotAll(axis, pi/2);
        for (int i = 0; i < 3; ++i) {
            near(b.pos[i], quarter_turn(positions[i], axis));
            near(b.vel[i], quarter_turn(velocities[i], axis));
            near(b.w[i], quarter_turn({0,0,1}, axis));
            near(b.vel[i].norm(), 1);
        }
        near((b.pos[2]-b.pos[1]).norm(), std::sqrt(20.0));
        near(b.getCOM(), quarter_turn({1,1,0}, axis));
        aggregate_transformations::rotAll(b, axis, -pi/2);
        for (int i = 0; i < 3; ++i) {
            near(b.pos[i], positions[i]);
            near(b.vel[i], velocities[i]);
            near(b.w[i], {0,0,1});
        }
        auxiliary_state_unchanged(b);
        b.freeMemory();
    }
}
}

int main()
{
    translation_and_velocity();
    spins();
    rotations();
    std::cout << "Aggregate transformation checks passed.\n";
}
