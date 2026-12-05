// Analytic aggregate measurements; no force evaluation or simulation loop.
#include "../Collider/ball_group.hpp"
#include "../Collider/aggregate_properties.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>

static void near(double actual, double expected)
{
    assert(std::isfinite(actual));
    assert(std::abs(actual-expected) <= 1e-12*std::max(1.0,std::abs(expected)));
}
static void near(const vec3& a, const vec3& b)
{
    for (int i=0; i<3; ++i) near(a[i],b[i]);
}
static void near(const mat3& a, const mat3& b)
{
    for (int i=0; i<3; ++i) near(a[i],b[i]);
}

int main()
{
    std::cout << "==============STARTING AGGREGATE PROPERTY TESTS=============="<<std::endl;

    Ball_group b(3,false);
    b.allocate_weld_group(2);
    b.group[0]=b.group[1]=0; b.group[2]=1;
    b.m[0]=1; b.m[1]=3; b.m[2]=2;
    b.R[0]=1; b.R[1]=2; b.R[2]=3;
    b.pos[0]={-3,-6,0}; b.pos[1]={1,2,0}; b.pos[2]={5,2,1};
    b.vel[0]={1,2,3}; b.vel[1]={3,-2,1}; b.vel[2]={-1,4,0};
    b.attrs.m_total=999;
    near(b.getMass(),6); near(b.attrs.m_total,6);
    near(b.getMass(),6); // Does not accumulate on repeated calls.
    near(b.getCOM(),{5.0/3,2.0/3,1.0/3});
    near(b.calc_momentum(""),{8,4,6});
    near(b.getVCOM(),{4.0/3,2.0/3,1});
    // Preserve the public methods' cached-mass denominator, including when stale.
    b.attrs.m_total=12;
    near(b.getCOM(),{5.0/6,1.0/3,1.0/6});
    near(b.getVCOM(),{2.0/3,1.0/3,0.5});
    b.getMass();
    near(b.calc_group_mass(0),4); near(b.calc_group_mass(1),2);
    near(b.calc_group_mass(99),0);
    near(b.calc_group_com(0),{0,0,0}); near(b.calc_group_com(1),{5,2,1});
    b.attrs.r_min=99; b.attrs.r_max=-99;
    near(b.getRmin(),1); near(b.attrs.r_min,1);
    near(b.getRmax(),3); near(b.attrs.r_max,3);
    near(b.getMmin(),1); near(b.getMmax(),3);
    // Existing multi-particle radius measures centers, without adding monomer R.
    near(b.getRadius({0,0,0}),std::sqrt(45.0));
    const mat3 world = {{vec3{53.2,-24,0},vec3{-24,17.2,0},vec3{0,0,65.2}}};
    near(b.calc_group_moi_world(0,{0,0,0}),world);
    const mat3 singleton = {{vec3{7.2,0,0},vec3{0,7.2,0},vec3{0,0,7.2}}};
    near(b.calc_group_moi_world(1,b.pos[2]),singleton);
    for (int i=0; i<2; ++i) b.rigid.offset_body[i]=b.pos[i];
    b.rigid.offset_body[2]={0,0,0};
    near(b.calc_group_moi_local(0),world);
    near(b.calc_group_moi_local(1),singleton);
    // Body axes rotated +90 degrees about z: local coordinates=(world y,-world x,z).
    b.rigid.offset_body[0]={-6,3,0}; b.rigid.offset_body[1]={2,-1,0};
    const mat3 local = {{vec3{17.2,24,0},vec3{24,53.2,0},vec3{0,0,65.2}}};
    near(b.calc_group_moi_local(0),local);
    const vec3 shift={10,-4,2};
    for (int i=0; i<3; ++i) b.pos[i]+=shift;
    near(b.getCOM(),vec3{5.0/3,2.0/3,1.0/3}+shift);
    near(b.calc_group_moi_world(0,shift),world);
    near(b.getRadius(shift),std::sqrt(45.0));
    // Direct read-only entry points work through const Ball_group references.
    const Ball_group& view=b;
    near(aggregate_properties::calc_group_com(view,0),shift);
    near(aggregate_properties::calc_group_moi_world(view,0,shift),world);
    b.freeMemory();

    Ball_group one(1,false);
    one.R[0]=2; one.m[0]=5; one.pos[0]={9,8,7}; one.vel[0]={1,2,3};
    one.getMass();
    near(one.getCOM(),one.pos[0]); near(one.getVCOM(),one.vel[0]);
    near(one.getRadius({-100,0,0}),2); // Existing single-particle special case.
    near(one.getRmin(),2); near(one.getRmax(),2);
    near(one.getMmin(),5); near(one.getMmax(),5);
    one.freeMemory();
    std::cout << "Aggregate property checks passed.\n";
    std::cout << "==============END STEP RECORDING TESTS==============\n"<<std::endl;

}
