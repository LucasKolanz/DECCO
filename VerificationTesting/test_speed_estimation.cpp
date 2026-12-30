// Analytic speed-estimation fixtures; no force loop or simulation is run.
#include "../Collider/ball_group.hpp"
#include "../Collider/timestep_control.hpp"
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

void maximum_speed()
{
    Ball_group b(3, interactions::linear_vdw);
    b.attrs.dt=0.25;
    b.attrs.v_collapse=99;
    for (double soc : {-1.0, 0.0, 1.0}) {
        b.attrs.soc=soc;
        b.attrs.v_max=123;
        b.vel[0]={3,4,0}; b.vel[1]={0,0,-12}; b.vel[2]={1,2,2};
        // The fastest particle is distant and moving outward. Positive soc
        // currently does not exclude it. Angular speed is also not included.
        b.pos[0]={0,0,0}; b.pos[1]={0,0,-1000}; b.pos[2]={1,0,0};
        b.w[0]={1000,0,0};
        near(b.getVelMax(),12);
        near(b.attrs.v_max,12);
        near(b.vel[1].z,-12);
        b.vel[1]={0,0,0};
        near(timestep_control::getVelMax(b),5);
        near(b.attrs.v_max,5); // Recomputed, not the historical maximum.
        b.vel[0]=b.vel[2]={0,0,0};
        near(b.getVelMax(),0);
        near(b.attrs.v_collapse,99); // Collapse speed is combined elsewhere.
        near(b.attrs.dt,0.25);
        near(b.w[0].x,1000);
    }
    b.freeMemory();

    Ball_group empty(0, interactions::linear_vdw);
    for (double soc : {0.0, 1.0}) {
        empty.attrs.soc=soc;
        empty.attrs.v_max=123;
        near(empty.getVelMax(),0);
        near(empty.attrs.v_max,0);
    }
    empty.freeMemory();
}

void collapse_speed()
{
    Ball_group b(2, interactions::linear_vdw);
    b.attrs.r_min=b.attrs.r_max=1;
    b.attrs.interactions.vdw.min_effective_separation=1;
    b.attrs.initial_radius=2;
    b.m[0]=4; b.m[1]=1;
    b.attrs.dt=0.25;
    b.attrs.interactions.linear.loading_stiffness=77; b.attrs.interactions.linear.unloading_stiffness=88;
    b.attrs.v_max=99;
    b.vel[0]={3,4,0}; b.vel[1]={0,0,-12};
    b.pos[0]={0,0,0}; b.pos[1]={100,0,0};
    b.PE=11; b.KE=22;

    // At the first gap (1), the legacy VDW formula gives F=32*Ha/2025.
    // Ha below gives F=150, a=150, v=15 and displacement=1.5 at dt=0.1.
    // This crosses the target distance (1) without triggering a retry (>2).
    b.attrs.interactions.vdw.hamaker_constant=9492.1875;
    b.attrs.v_collapse=123;
    b.calc_v_collapse();
    near(b.attrs.v_collapse,15);
    // The minimum mass, not the first particle's mass, determines acceleration.
    std::swap(b.m[0],b.m[1]);
    timestep_control::calc_v_collapse(b);
    near(b.attrs.v_collapse,15);
    b.m[0]*=2; b.m[1]*=2; b.attrs.interactions.vdw.hamaker_constant*=2;
    b.calc_v_collapse();
    near(b.attrs.v_collapse,15);

    // F=600 and m_min=1: the first attempt travels 6 and is discarded.
    // Retrying with dt=0.05 gives v=30, displacement=1.5, and terminates.
    b.m[0]=4; b.m[1]=1;
    b.attrs.interactions.vdw.hamaker_constant=37968.75;
    b.calc_v_collapse();
    near(b.attrs.v_collapse,30);

    // No fall interval: the previous estimate is reset without taking a step.
    b.attrs.initial_radius=b.attrs.interactions.vdw.min_effective_separation;
    b.calc_v_collapse();
    near(b.attrs.v_collapse,0);

    // No adhesion means no progress through a positive fall interval. The
    // legacy iteration cap supplies 1 cm/s (and emits its existing warning).
    b.attrs.initial_radius=2;
    b.attrs.interactions.vdw.hamaker_constant=0;
    b.calc_v_collapse();
    near(b.attrs.v_collapse,1);

    near(b.attrs.dt,0.25); near(b.attrs.interactions.linear.loading_stiffness,77); near(b.attrs.interactions.linear.unloading_stiffness,88);
    near(b.attrs.v_max,99);
    near(b.vel[0].x,3); near(b.vel[0].y,4); near(b.vel[1].z,-12);
    near(b.pos[1].x,100);
    near(b.PE,11); near(b.KE,22);
    b.freeMemory();
}
}

int main()
{
    std::cout << "==============STARTING SPEED ESTIMATION TESTS==============\n";
    maximum_speed();
    collapse_speed();
    std::cout << "Maximum-speed and collapse-speed checks passed.\n";
    std::cout << "==============END SPEED ESTIMATION TESTS==============\n\n";
}
