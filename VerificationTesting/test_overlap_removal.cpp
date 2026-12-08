// Analytic setup-only fixtures; no physical force or timestep loop is run.
#include "../Collider/ball_group.hpp"
#include "../Collider/particle_initialization.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>

namespace {
void near(double actual, double expected)
{
    assert(std::isfinite(actual));
    assert(std::abs(actual-expected) <= 1e-12*std::max(1.0,std::abs(expected)));
}
void near(const vec3& actual, const vec3& expected)
{
    near(actual.x,expected.x); near(actual.y,expected.y); near(actual.z,expected.z);
}

void setup(Ball_group& b)
{
    // The cached minimum radius gives an exactly representable step of 0.125.
    b.attrs.r_min=1.25;
    b.attrs.dt=0.375;
    b.attrs.initial_radius=99;
    b.attrs.m_total=77;
    b.PE=11; b.KE=22;
    b.rigid.resize(1,b.attrs.num_particles);
    b.rigid.pos[0]={7,8,9};
    for (int i=0; i<b.attrs.num_particles; ++i) {
        b.R[i]=1.25;
        b.m[i]=1+6*i;
        b.group[i]=0;
        b.vel[i]={1,2,3}; b.velh[i]={4,5,6};
        b.w[i]={7,8,9}; b.wh[i]={10,11,12};
        b.acc[i]={13,14,15}; b.aacc[i]={16,17,18};
    }
}

void unchanged_except_positions_and_acc(const Ball_group& b)
{
    near(b.attrs.r_min,1.25); near(b.attrs.dt,0.375);
    near(b.attrs.initial_radius,99); near(b.attrs.m_total,77);
    near(b.PE,11); near(b.KE,22);
    near(b.rigid.pos[0],{7,8,9});
    for (int i=0; i<b.attrs.num_particles; ++i) {
        near(b.m[i],1+6*i);
        assert(b.group[i]==0);
        near(b.vel[i],{1,2,3}); near(b.velh[i],{4,5,6});
        near(b.w[i],{7,8,9}); near(b.wh[i],{10,11,12});
        near(b.acc[i],{0,0,0}); near(b.aacc[i],{16,17,18});
    }
}

void already_separated()
{
    for (double separation : {2.5, 3.0}) { // Exact touching and a positive gap.
        Ball_group b(2, false);
        setup(b);
        b.pos[0]={0,2,3}; b.pos[1]={separation,2,3};
        b.pushApart();
        near(b.pos[0],{0,2,3}); near(b.pos[1],{separation,2,3});
        unchanged_except_positions_and_acc(b);
        b.freeMemory();
    }
    for (int n : {0,1}) {
        Ball_group b(n, false);
        setup(b);
        if (n) b.pos[0]={4,5,6};
        particle_initialization::pushApart(b);
        if (n) near(b.pos[0],{4,5,6});
        unchanged_except_positions_and_acc(b);
        b.freeMemory();
    }
}

void overlapping_pair(bool unequal_radii, bool welded)
{
    Ball_group b(2, false);
    setup(b);
    b.attrs.weld=welded;
    if (unequal_radii) b.R[1]=2.5;
    const double separation=unequal_radii ? 3.375 : 2.125;
    b.pos[0]={0,2,3}; b.pos[1]={separation,2,3};
    const Ball_group& view=b;
    if (welded) particle_initialization::pushApart(view);
    else view.pushApart();
    // Initial overlap=0.375. Two passes move each center by 0.25, leaving
    // a gap of 0.125. Unequal masses do not weight this geometric displacement.
    near(b.pos[0],{-0.25,2,3}); near(b.pos[1],{separation+0.25,2,3});
    near((b.pos[1]-b.pos[0]).norm()-b.R[0]-b.R[1],0.125);
    near(b.R[0],1.25); near(b.R[1],unequal_radii ? 2.5 : 1.25);
    unchanged_except_positions_and_acc(b);
    // A second call must not continue displacing a separated pair.
    b.pushApart();
    near(b.pos[0],{-0.25,2,3}); near(b.pos[1],{separation+0.25,2,3});
    unchanged_except_positions_and_acc(b);
    b.freeMemory();
}

void simultaneous_contacts()
{
    Ball_group b(3, false);
    setup(b);
    b.pos[0]={0,0,0}; b.pos[1]={2.375,0,0}; b.pos[2]={0,2.375,0};
    b.pushApart();
    // Particle 0 has two equal perpendicular overlaps. Their vector sum is
    // normalized once, so it moves diagonally by one step, not two steps.
    const double component=0.125/std::sqrt(2.0);
    near(b.pos[0],{-component,-component,0});
    near(b.pos[1],{2.5,0,0}); near(b.pos[2],{0,2.5,0});
    for (int i=0; i<3; ++i)
        for (int j=i+1; j<3; ++j)
            assert((b.pos[j]-b.pos[i]).norm() >= b.R[i]+b.R[j]);
    unchanged_except_positions_and_acc(b);
    b.freeMemory();
}
}

int main()
{
    std::cout << "==============STARTING OVERLAP REMOVAL TESTS==============\n";
    already_separated();
    for (bool unequal : {false,true})
        for (bool welded : {false,true}) overlapping_pair(unequal,welded);
    simultaneous_contacts();
    std::cout << "Geometric overlap-removal checks passed.\n";
    std::cout << "==============END OVERLAP REMOVAL TESTS==============\n\n";
}
