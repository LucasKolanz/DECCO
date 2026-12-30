// Analytic step fixtures: no simulation files.
#include "../Collider/ball_group.hpp"
#include "../Collider/motion_integration.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>

namespace {
void near(double actual, double expected)
{
    assert(std::isfinite(actual));
    assert(std::abs(actual - expected) <= 1e-12*std::max(1.0, std::abs(expected)));
}

void near(const vec3& actual, const vec3& expected)
{
    for (int k = 0; k < 3; ++k) near(actual[k], expected[k]);
}

#ifndef GPU_ENABLE
void jkr_pair_velocity_update()
{
    // Equal masses with opposite initial accelerations. The particles move
    // apart and remain outside contact, isolating the velocity update.
    Ball_group b(2, interactions::wada);
    b.attrs.dt = 0.25;
    b.JKRpropertiesInit(quartz);
    b.JKRreducedInit();
    b.pos[0] = {-2,0,0};
    b.pos[1] = { 2,0,0};
    b.acc[0] = {-2,0,0};
    b.acc[1] = { 2,0,0};
    b.sim_one_step_JKR(1, false);
    near(b.vel[0], {-0.25,0,0});
    near(b.vel[1], { 0.25,0,0});
    near(b.vel[0] + b.vel[1], {0,0,0});
}
#endif

void seed_recording(Ball_group& b)
{
    b.buffers.particles.assign(12, -99);
    b.buffers.energy.assign(6, -88);
    b.KE = 10;
    b.PE = 5;
    b.mom = {1,2,3};
    b.ang_mom = {4,5,6};
    b.attrs.num_writes = 7;
    b.attrs.simTimeElapsed = 0.125;
}

void recording_unchanged(const Ball_group& b)
{
    assert(std::all_of(b.buffers.particles.begin(), b.buffers.particles.end(), [](double v){return v == -99;}));
    assert(std::all_of(b.buffers.energy.begin(), b.buffers.energy.end(), [](double v){return v == -88;}));
    near(b.KE, 10);
    near(b.PE, 5);
    near(b.mom, {1,2,3});
    near(b.ang_mom, {4,5,6});
    assert(b.attrs.num_writes == 7);
    near(b.attrs.simTimeElapsed, 0.125);
}

void particles()
{
    Ball_group b(2, interactions::linear_vdw);
    b.attrs.weld = false;
    b.attrs.dt = 0.5;
    seed_recording(b);
    for (int i = 0; i < 2; ++i) {
        const double sign = i == 0 ? 1 : -1;
        b.pos[i] = sign*vec3{1,2,3};
        b.vel[i] = sign*vec3{2,-1,0.5};
        b.w[i] = sign*vec3{0.2,0.4,-0.6};
        b.acc[i] = sign*vec3{4,2,-2};
        b.aacc[i] = sign*vec3{0.8,-1.6,2.4};
        b.velh[i] = b.wh[i] = {99,99,99};
    }
    b.half_step_updates();
    for (int i = 0; i < 2; ++i) {
        const double sign = i == 0 ? 1 : -1;
        near(b.pos[i], sign*vec3{2.5,1.75,3});
        near(b.velh[i], sign*vec3{3,-0.5,0});
        near(b.wh[i], sign*vec3{0.4,0,0});
        near(b.vel[i], sign*vec3{2,-1,0.5});
        near(b.w[i], sign*vec3{0.2,0.4,-0.6});
        near(b.acc[i], {0,0,0});
        near(b.aacc[i], {0,0,0});
        // New endpoint forces differ from the initial ones.
        b.acc[i] = sign*vec3{-2,6,4};
        b.aacc[i] = sign*vec3{-0.4,0.8,1.2};
    }
    recording_unchanged(b);
    motion_integration::advance_velocities(b);
    for (int i = 0; i < 2; ++i) {
        const double sign = i == 0 ? 1 : -1;
        near(b.pos[i], sign*vec3{2.5,1.75,3});
        near(b.vel[i], sign*vec3{2.5,1,1});
        near(b.w[i], sign*vec3{0.3,0.2,0.3});
        near(b.velh[i], sign*vec3{3,-0.5,0});
        near(b.wh[i], sign*vec3{0.4,0,0});
        near(b.acc[i], sign*vec3{-2,6,4});
        near(b.aacc[i], sign*vec3{-0.4,0.8,1.2});
    }
    recording_unchanged(b);
    b.freeMemory();
}

void welded()
{
    Ball_group b(4, interactions::linear_vdw);
    b.attrs.weld = true;
    b.attrs.dt = 0.5;
    b.allocate_weld_group(2);
    seed_recording(b);
    // Interleave group membership so reconstruction cannot assume contiguous IDs.
    b.group[0] = b.group[2] = 1;
    b.group[1] = b.group[3] = 0;
    const double h = std::sqrt(0.5);
    b.rigid.q[0] = {h,{h,0,0}}; // 90 degrees about x.
    b.rigid.q[1] = {h,{0,0,h}}; // 90 degrees about z.
    b.rigid.pos[0] = {2,3,4};
    b.rigid.pos[1] = {-2,0,1};
    b.rigid.vel[0] = {1,0,0};
    b.rigid.vel[1] = {0,1,0};
    b.rigid.acc[0] = {2,0,0};
    b.rigid.acc[1] = {0,-2,0};
    b.rigid.w[0] = {0,0,pi/2};
    b.rigid.w[1] = {0,0,-0.5};
    b.rigid.aacc[0] = {0,0,2*pi};
    b.rigid.aacc[1] = {0,0,2};
    for (int i = 0; i < 4; ++i) {
        const double sign = i < 2 ? 1 : -1;
        const int g = b.group[i];
        b.rigid.offset_body[i] = {sign*(g == 0 ? 1 : 2),0,0};
        b.pos[i] = g == 0 ? vec3{2+sign,3,4} : vec3{-2,2*sign,1};
        b.vel[i] = g == 0 ? vec3{1,sign*pi/2,0} : vec3{sign,1,0};
        b.w[i] = b.rigid.w[g];
        b.acc[i] = b.aacc[i] = {99,99,99};
    }
    motion_integration::half_step_updates(b);
    near(b.rigid.pos[0], {2.75,3,4});
    near(b.rigid.pos[1], {-2,0.25,1});
    // A quarter turn around world z maps body x onto world y for group 0.
    near(b.rigid.q[0].localToWorld({1,0,0}), {0,1,0});
    near(b.rigid.q[0].localToWorld({0,1,0}), {0,0,1});
    near(b.rigid.q[1].localToWorld({1,0,0}), {0,1,0});
    for (int g = 0; g < 2; ++g) {
        near(b.rigid.acc[g], {0,0,0});
        near(b.rigid.aacc[g], {0,0,0});
    }
    for (int i = 0; i < 4; ++i) {
        const double sign = i < 2 ? 1 : -1;
        const int g = b.group[i];
        near(b.pos[i], g == 0 ? vec3{2.75,3+sign,4} : vec3{-2,0.25+2*sign,1});
        near(b.velh[i], g == 0 ? vec3{1.5-sign*pi,0,0} : vec3{0,0.5,0});
        near(b.wh[i], g == 0 ? vec3{0,0,pi} : vec3{0,0,0});
        near(b.vel[i], g == 0 ? vec3{1,sign*pi/2,0} : vec3{sign,1,0});
        near(b.w[i], g == 0 ? vec3{0,0,pi/2} : vec3{0,0,-0.5});
        near(b.acc[i], {0,0,0});
        near(b.aacc[i], {0,0,0});
    }
    recording_unchanged(b);
    // Supply group accelerations as if the force-reduction phase had completed.
    b.rigid.acc[0] = {-2,4,0};
    b.rigid.acc[1] = {4,0,0};
    b.rigid.aacc[0] = {0,0,-2*pi};
    b.rigid.aacc[1] = {0,0,4};
    b.full_step_updates(false, 0);
    near(b.rigid.vel[0], {1,1,0});
    near(b.rigid.vel[1], {1,0.5,0});
    near(b.rigid.w[0], {0,0,pi/2});
    near(b.rigid.w[1], {0,0,1});
    for (int i = 0; i < 4; ++i) {
        const double sign = i < 2 ? 1 : -1;
        const int g = b.group[i];
        near(b.pos[i], g == 0 ? vec3{2.75,3+sign,4} : vec3{-2,0.25+2*sign,1});
        near(b.vel[i], g == 0 ? vec3{1-sign*pi/2,1,0} : vec3{1-2*sign,0.5,0});
        near(b.w[i], g == 0 ? vec3{0,0,pi/2} : vec3{0,0,1});
        near(b.velh[i], g == 0 ? vec3{1.5-sign*pi,0,0} : vec3{0,0.5,0});
        near(b.wh[i], g == 0 ? vec3{0,0,pi} : vec3{0,0,0});
        near(b.rigid.offset_body[i], {sign*(g == 0 ? 1 : 2),0,0});
    }
    recording_unchanged(b);
    b.freeMemory();
}

void zero_dt(bool welded)
{
    Ball_group b(1, interactions::linear_vdw);
    b.attrs.weld = welded;
    b.attrs.dt = 0;
    seed_recording(b);
    b.pos[0] = {1,2,3};
    b.vel[0] = {4,5,6};
    b.w[0] = {0,0,2};
    b.acc[0] = b.aacc[0] = {9,8,7};
    b.group[0] = 0;
    if (welded) {
        b.allocate_weld_group(1);
        b.init_weld_vectors();
        b.rigid.acc[0] = b.rigid.aacc[0] = {9,8,7};
    }
    b.half_step_updates();
    b.advance_velocities();
    near(b.pos[0], {1,2,3});
    near(b.vel[0], {4,5,6});
    near(b.velh[0], {4,5,6});
    near(b.w[0], {0,0,2});
    near(b.wh[0], {0,0,2});
    near(b.acc[0], {0,0,0});
    near(b.aacc[0], {0,0,0});
    recording_unchanged(b);
    b.freeMemory();
}
}

int main()
{
#ifndef GPU_ENABLE
    jkr_pair_velocity_update();
#endif
    particles();
    welded();
    zero_dt(false);
    zero_dt(true);
    std::cout << "Motion integration checks passed.\n";
}
