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
    b.attrs.interactions.models = interactions::linear_vdw;
    b.attrs.weld=false;
    b.attrs.interactions.vdw.hamaker_constant=6;
    b.attrs.interactions.linear.loading_stiffness=8;
    b.attrs.interactions.linear.unloading_stiffness=99;
    b.attrs.G=123; // These legacy energy helpers omit gravity.
    b.attrs.interactions.vdw.min_effective_separation=1;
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

void all_pairs_and_small_groups()
{
    Ball_group b(3, interactions::linear_vdw);
    setup(b);
    b.R[1]=2;
    b.pos[2]={9,0,0};
    const double expected=-(4.0/7+4.0/15+std::log(7.0/15))
                          -(2.0/77+2.0/81+std::log(77.0/81))
                          -(4.0/16+4.0/24+std::log(2.0/3));
    near(b.calc_noncontact_PE(),expected);
    b.move({3,-2,1});
    near(b.calc_noncontact_PE(),expected);
    b.attrs.interactions.models = interactions::linear_none;
    near(b.calc_noncontact_PE(),0);
    untouched(b);
    b.freeMemory();
    for (int count : {0,1}) {
        Ball_group single(count, interactions::linear_vdw);
        setup(single);
        near(single.calc_noncontact_PE(),0);
        near(single.PE,77);
        untouched(single);
        single.freeMemory();
    }
}
void effective_spheres_and_eta()
{
    Ball_group projectile(1, interactions::linear_vdw), target(1, interactions::linear_vdw);
    setup(projectile); setup(target);
    target.R[0]=2;
    target.pos[0]={100,0,0};
    // Effective radii are 3 and 6; the existing estimate uses h=3+6.
    const double expected=-(4.0/27+4.0/35+std::log(27.0/35));
    near(collision_setup::calc_group_noncontact_PE(projectile.attrs,projectile,target),expected);
    near(potential_energy::calc_group_noncontact_PE(projectile.attrs,target,projectile),expected);
    // Preserve the radius-based estimate, which does not use COM separation.
    target.pos[0]={200,0,0};
    near(potential_energy::calc_group_noncontact_PE(projectile.attrs,projectile,target),expected);
    near(projectile.PE,77); near(target.PE,77);
    near(collision_setup::calc_eta_velocity(projectile.attrs,2,projectile,target),std::sqrt(8*std::abs(expected)));
    near(projectile.attrs.v_custom,std::sqrt(8*std::abs(expected)));
    projectile.attrs.interactions.models = interactions::linear_none;
    near(collision_setup::calc_group_noncontact_PE(projectile.attrs,projectile,target),0);
    try {
        collision_setup::calc_eta_velocity(projectile.attrs,2,projectile,target);
        assert(false);
    } catch (const std::invalid_argument&) {}
    untouched(projectile); untouched(target);
    projectile.freeMemory(); target.freeMemory();
}
}
int main()
{
    all_pairs_and_small_groups();
    effective_spheres_and_eta();
    std::cout << "Potential energy checks passed.\n";
}
