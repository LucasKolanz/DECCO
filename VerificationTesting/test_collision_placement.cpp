// Analytic setup geometry; no force evaluation or simulation timesteps.
#include "../Collider/ball_group.hpp"
#include "../Collider/collision_setup.hpp"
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
void setup(Ball_group& b, double radius)
{
    b.attrs.r_min=radius;
    b.attrs.dt=0.25; b.attrs.initial_radius=99; b.attrs.m_total=77;
    b.PE=11; b.KE=22;
    b.rigid.resize(1,b.attrs.num_particles);
    b.rigid.pos[0]={7,8,9};
    for (int i=0; i<b.attrs.num_particles; ++i) {
        b.R[i]=radius; b.m[i]=i+1; b.group[i]=0;
        b.pos[i]={0,5.0*i,0};
        b.vel[i]={1,2,3}; b.velh[i]={4,5,6};
        b.w[i]={7,8,9}; b.wh[i]={10,11,12};
        b.acc[i]={13,14,15}; b.aacc[i]={16,17,18};
    }
}
void check_other_state(const Ball_group& b, double radius)
{
    near(b.attrs.r_min,radius);
    near(b.attrs.dt,0.25); near(b.attrs.initial_radius,99); near(b.attrs.m_total,77);
    near(b.PE,11); near(b.KE,22);
    near(b.rigid.pos[0],{7,8,9});
    for (int i=0; i<b.attrs.num_particles; ++i) {
        near(b.R[i],radius); near(b.m[i],i+1); assert(b.group[i]==0);
        near(b.vel[i],{1,2,3}); near(b.velh[i],{4,5,6});
        near(b.w[i],{7,8,9}); near(b.wh[i],{10,11,12});
        near(b.acc[i],{13,14,15}); near(b.aacc[i],{16,17,18});
    }
}
void expect_overlap(Ball_group& p, Ball_group& t, bool expected)
{
    assert(::is_touching(p,t)==expected);
    assert(collision_setup::is_touching(p,t)==expected);
    assert(collision_setup::is_touching(t,p)==expected);
}
void overlap_query()
{
    Ball_group p(2,false), t(2,false), empty(0,false);
    setup(p,1); setup(t,0.5); setup(empty,1);
    // Only the final pair can overlap; the earlier pairs are far apart.
    p.pos[0]={-20,0,0}; p.pos[1]={0,0,0};
    t.pos[0]={20,0,0}; t.pos[1]={0,1.5,0};
    expect_overlap(p,t,false); // Exact touching is not overlap.
    t.pos[1]={0,1.75,0}; expect_overlap(p,t,false);
    t.pos[1]={0,1.25,0}; expect_overlap(p,t,true);
    t.pos[1]={0,0,0}; expect_overlap(p,t,true); // Coincident centers are detected.
    expect_overlap(empty,t,false);
    expect_overlap(p,empty,false);
    expect_overlap(empty,empty,false);
    near(p.pos[0],{-20,0,0}); near(p.pos[1],{0,0,0});
    near(t.pos[0],{20,0,0}); near(t.pos[1],{0,0,0});
    check_other_state(p,1); check_other_state(t,0.5);
    p.freeMemory(); t.freeMemory(); empty.freeMemory();
}
void separation(bool small_projectile, double direction_scale, bool module_entry)
{
    Ball_group p(2,false), t(2,false);
    const double pr=small_projectile ? 0.5 : 1;
    const double tr=small_projectile ? 1 : 0.5;
    setup(p,pr); setup(t,tr);
    p.attrs.weld=t.attrs.weld=true;
    for (int i=0; i<2; ++i) p.pos[i].x=0.125;
    const vec3 direction={-direction_scale,0,0};
    if (module_entry) collision_setup::moveApart(direction,p,t);
    else ::moveApart(direction,p,t);
    // Sum of radii=1.5. Unit direction: three 0.5 shifts. Double-length
    // direction: two 1.0 shifts. The supplied direction is not normalized.
    const double final_x=direction_scale==1 ? 1.625 : 2.125;
    for (int i=0; i<2; ++i) {
        near(p.pos[i],{final_x,5.0*i,0});
        near(t.pos[i],{0,5.0*i,0});
    }
    near(p.pos[1]-p.pos[0],{0,5,0}); // Whole aggregate translates intact.
    expect_overlap(p,t,false);
    check_other_state(p,pr); check_other_state(t,tr);
    ::moveApart(direction,p,t); // Already separated: no further displacement.
    near(p.pos[0],{final_x,0,0}); near(p.pos[1],{final_x,5,0});
    p.freeMemory(); t.freeMemory();
}
void exact_touch_and_empty()
{
    Ball_group p(1,false), t(1,false), empty(0,false);
    setup(p,1); setup(t,0.5); setup(empty,1);
    p.pos[0]={0,0,0}; t.pos[0]={1.5,0,0};
    collision_setup::moveApart({-1,0,0},p,t);
    near(p.pos[0],{0,0,0}); near(t.pos[0],{1.5,0,0});
    ::moveApart({-1,0,0},p,empty);
    collision_setup::moveApart({-1,0,0},empty,t);
    near(p.pos[0],{0,0,0}); near(t.pos[0],{1.5,0,0});
    // A coincident pair separates to exact touching after three 0.5 shifts.
    t.pos[0]={0,0,0};
    ::moveApart({0,-1,0},p,t);
    near(p.pos[0],{0,1.5,0}); near(t.pos[0],{0,0,0});
    expect_overlap(p,t,false);
    check_other_state(p,1); check_other_state(t,0.5);
    p.freeMemory(); t.freeMemory(); empty.freeMemory();
}
}
int main()
{
    std::cout << "==============STARTING COLLISION PLACEMENT TESTS==============\n";
    overlap_query();
    for (bool small : {false,true})
        for (double scale : {1.0,2.0})
            for (bool module : {false,true}) separation(small,scale,module);
    exact_touch_and_empty();
    std::cout << "Collision overlap and aggregate-placement checks passed.\n";
    std::cout << "==============END COLLISION PLACEMENT TESTS==============\n\n";
}
