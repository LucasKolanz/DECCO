// Analytic cache and group-label fixtures; no simulation timesteps are run.
#include "../Collider/ball_group.hpp"
#include "../Collider/aggregate_properties.hpp"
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

void cached_properties()
{
    Ball_group b(3, interactions::linear_vdw);
    b.R[0]=0.5; b.R[1]=1; b.R[2]=2;
    b.m[0]=1; b.m[1]=2; b.m[2]=1;
    b.pos[0]={0,0,0}; b.pos[1]={2,0,0}; b.pos[2]={8,0,0};
    b.vel[0]={3,4,0}; b.vel[1]={0,0,-9}; b.vel[2]={1,2,2};
    for (int i=0; i<3; ++i) {
        b.group[i]=i;
        b.acc[i]={7,8,9}; b.w[i]={4,5,6};
    }
    // Stale caches must be refreshed before COM is used to measure radius.
    b.attrs.m_total=100;
    b.attrs.r_min=b.attrs.r_max=100;
    b.attrs.initial_radius=100;
    b.attrs.v_max=100;
    b.attrs.soc=1;
    b.attrs.dt=0.25; b.attrs.v_collapse=77;
    b.attrs.num_groups=99;
    b.PE=11; b.KE=22;
    b.calc_helpfuls();
    near(b.attrs.r_min,0.5); near(b.attrs.r_max,2);
    near(b.attrs.m_total,4); near(b.attrs.v_max,9);
    // COM x=3; legacy radius is max center-to-COM distance, excluding radii.
    near(b.attrs.initial_radius,5); near(b.attrs.soc,13);

    // Preserve the existing radius while refreshing the other quantities.
    b.R[0]=1; b.R[1]=3;
    b.m[1]=1; b.m[2]=2;
    b.vel[0]={0,1,0}; b.vel[1]={0,2,0}; b.vel[2]={0,0,0};
    b.attrs.m_total=-1;
    aggregate_properties::calc_helpfuls(b,false);
    near(b.attrs.r_min,1); near(b.attrs.r_max,3);
    near(b.attrs.m_total,4); near(b.attrs.v_max,2);
    near(b.attrs.initial_radius,5); near(b.attrs.soc,17);
    b.calc_helpfuls(true);
    near(b.attrs.initial_radius,4.5); near(b.attrs.soc,16.5);

    const vec3 shift={10,-5,2};
    for (int i=0; i<3; ++i) b.pos[i]+=shift;
    aggregate_properties::calc_helpfuls(b,true);
    near(b.attrs.initial_radius,4.5); near(b.attrs.soc,16.5);
    near(b.pos[0],shift); near(b.pos[1],vec3{2,0,0}+shift);
    near(b.pos[2],vec3{8,0,0}+shift);
    near(b.vel[0],{0,1,0}); near(b.vel[1],{0,2,0}); near(b.vel[2],{0,0,0});
    for (int i=0; i<3; ++i) {
        assert(b.group[i]==i);
        near(b.acc[i],{7,8,9}); near(b.w[i],{4,5,6});
    }
    near(b.attrs.dt,0.25); near(b.attrs.v_collapse,77);
    assert(b.attrs.num_groups==99); // This helper does not refresh group count.
    near(b.PE,11); near(b.KE,22);
    b.freeMemory();

    Ball_group single(1, interactions::linear_vdw);
    single.R[0]=0.75; single.m[0]=2;
    single.pos[0]={100,-20,30}; single.vel[0]={0,3,4};
    single.attrs.soc=1;
    single.calc_helpfuls();
    near(single.attrs.m_total,2); near(single.attrs.v_max,5);
    near(single.attrs.r_min,0.75); near(single.attrs.r_max,0.75);
    // The one-particle special case uses its physical radius, not zero.
    near(single.attrs.initial_radius,0.75); near(single.attrs.soc,3.75);
    single.freeMemory();
}

void group_counts()
{
    Ball_group b(5, interactions::linear_vdw);
    const int labels[]={2,7,2,7,-1};
    for (int i=0; i<5; ++i) b.group[i]=labels[i];
    b.attrs.num_groups=99;
    b.rigid.resize(1,5);
    b.rigid.pos[0]={3,4,5};
    assert(b.count_num_groups()==3);
    assert(aggregate_properties::count_num_groups(b)==3);
    assert(b.attrs.num_groups==99); // Queries leave the cache untouched.
    assert(b.set_num_groups()==3 && b.attrs.num_groups==3);
    assert(b.rigid.pos.size()==1 && b.rigid.offset_body.size()==5);
    near(b.rigid.pos[0],{3,4,5});
    for (int i=0; i<5; ++i) assert(b.group[i]==labels[i]);
    for (int i=0; i<5; ++i) b.group[i]=7;
    assert(aggregate_properties::set_num_groups(b)==1);
    assert(b.attrs.num_groups==1);
    assert(b.rigid.pos.size()==1 && b.rigid.offset_body.size()==5);
    near(b.rigid.pos[0],{3,4,5}); // Counting never rebuilds rigid state.
    b.freeMemory();

    Ball_group empty(0, interactions::linear_vdw);
    empty.attrs.num_groups=99;
    assert(empty.count_num_groups()==0 && empty.attrs.num_groups==99);
    assert(empty.set_num_groups()==0 && empty.attrs.num_groups==0);
    empty.freeMemory();
}
}

int main()
{
    std::cout << "==============STARTING AGGREGATE METADATA TESTS==============\n";
    cached_properties();
    group_counts();
    std::cout << "Cached aggregate properties and group-count checks passed.\n";
    std::cout << "==============END AGGREGATE METADATA TESTS==============\n\n";
}
