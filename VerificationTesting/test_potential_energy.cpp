// Analytic legacy-energy fixtures; no force evaluation or time integration.
#include "../Collider/ball_group.hpp"
#include "../Collider/potential_energy.hpp"
#include "../Collider/collision_setup.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>

namespace {
void near(double actual, double expected)
{
    assert(std::isfinite(actual));
    assert(std::abs(actual-expected)<=1e-12*std::max(1.0,std::abs(expected)));
}
void setup(Ball_group& b)
{
    b.attrs.JKR=false;
    b.attrs.weld=false;
    b.attrs.Ha=6;
    b.attrs.kin=8;
    b.attrs.kout=99;
    b.attrs.G=123; // These legacy energy helpers omit gravity.
    b.attrs.h_min=1;
    b.PE=77; b.KE=88;
    b.mom={1,2,3}; b.ang_mom={4,5,6};
    for (int i=0; i<b.attrs.num_particles; ++i) {
        b.R[i]=1;
        b.m[i]=1;
        b.pos[i]={4.0*i,0,0};
        b.group[i]=0;
        b.vel[i]={1,2,3}; b.w[i]={4,5,6};
        b.acc[i]={7,8,9}; b.aacc[i]={10,11,12};
    }
    for (int e=0; e<b.attrs.num_pairs; ++e) b.distances[e]=-99;
    b.attrs.m_total=b.attrs.num_particles;
}
void untouched(const Ball_group& b)
{
    near(b.KE,88);
    near(b.mom.x,1); near(b.mom.y,2); near(b.mom.z,3);
    near(b.ang_mom.x,4); near(b.ang_mom.y,5); near(b.ang_mom.z,6);
    for (int i=0; i<b.attrs.num_particles; ++i) {
        for (int k=0; k<3; ++k) {
            near(b.vel[i][k],k+1); near(b.w[i][k],k+4);
            near(b.acc[i][k],k+7); near(b.aacc[i][k],k+10);
        }
    }
    for (int e=0; e<b.attrs.num_pairs; ++e) near(b.distances[e],-99);
}
void pair_cases()
{
    Ball_group b(2,false);
    setup(b);
    b.R[1]=2;
    const double separated=-(4.0/7+4.0/15+std::log(7.0/15));
    near(b.calc_noncontact_PE(),separated);
    near(b.PE,77); // Query does not overwrite PE.
    b.updatePE();
    near(b.PE,separated);
    // Gap .5 is below h_min=1 but remains unclamped when particles are separated.
    b.pos[1]={3.5,0,0};
    const double close=-(16.0/13+16.0/45+std::log(13.0/45));
    near(potential_energy::calc_noncontact_PE(b),close);
    potential_energy::updatePE(b);
    near(b.PE,close);
    // Overlap .5 uses h_min for VDW and kin*(overlap/2)^2=.5 for elastic PE.
    b.pos[1]={2.5,0,0};
    near(b.calc_noncontact_PE(),separated);
    b.updatePE();
    near(b.PE,separated+0.5);
    b.updatePE(); // Recompute rather than accumulate.
    near(b.PE,separated+0.5);
    // Legacy helpers include same-group pairs even in welded mode.
    b.attrs.weld=true;
    b.updatePE();
    near(b.PE,separated+0.5);
    std::swap(b.R[0],b.R[1]); // Pair energy is symmetric in radii.
    b.updatePE();
    near(b.PE,separated+0.5);
    near(b.pos[1].x,2.5);
    untouched(b);
    b.freeMemory();
}
void all_pairs_and_small_groups()
{
    Ball_group b(3,false);
    setup(b);
    b.R[1]=2;
    b.pos[2]={9,0,0};
    const double expected=-(4.0/7+4.0/15+std::log(7.0/15))
                          -(2.0/77+2.0/81+std::log(77.0/81))
                          -(4.0/16+4.0/24+std::log(2.0/3));
    near(b.calc_noncontact_PE(),expected);
    b.updatePE();
    near(b.PE,expected);
    b.move({3,-2,1});
    near(b.calc_noncontact_PE(),expected);
    untouched(b);
    b.freeMemory();
    for (int count : {0,1}) {
        Ball_group single(count,false);
        setup(single);
        near(single.calc_noncontact_PE(),0);
        near(single.PE,77);
        single.updatePE();
        near(single.PE,0);
        untouched(single);
        single.freeMemory();
    }
}
void effective_spheres_and_eta()
{
    Ball_group projectile(1,false), target(1,false);
    setup(projectile); setup(target);
    target.R[0]=2;
    target.pos[0]={100,0,0};
    // Effective radii are 3 and 6; the existing estimate uses h=3+6.
    const double expected=-(4.0/27+4.0/35+std::log(27.0/35));
    near(projectile.calc_group_noncontact_PE(projectile,target),expected);
    near(collision_setup::calc_group_noncontact_PE(projectile.attrs,projectile,target),expected);
    near(potential_energy::calc_group_noncontact_PE(projectile.attrs,target,projectile),expected);
    // Preserve the radius-based estimate, which does not use COM separation.
    target.pos[0]={200,0,0};
    near(potential_energy::calc_group_noncontact_PE(projectile.attrs,projectile,target),expected);
    near(projectile.PE,77); near(target.PE,77);
    near(projectile.calc_eta_velocity(2,projectile,target),std::sqrt(8*std::abs(expected)));
    near(projectile.attrs.v_custom,std::sqrt(8*std::abs(expected)));
    untouched(projectile); untouched(target);
    projectile.freeMemory(); target.freeMemory();
}
}
int main()
{
    pair_cases();
    all_pairs_and_small_groups();
    effective_spheres_and_eta();
    std::cout << "Potential energy checks passed.\n";
}
