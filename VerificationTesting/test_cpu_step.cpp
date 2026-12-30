// Analytic single-step orchestration fixtures; run serially with temporary CSV IO.
#include "../Collider/ball_group.hpp"
#include "../Collider/simulation_runner.hpp"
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
void run_case(const std::string& folder, bool welded, bool contact,
              bool record, bool direct)
{
    Ball_group b(2, interactions::linear_vdw);
    fs::create_directories(folder);
    b.attrs.output_folder=folder+"/";
    b.attrs.data_type=1;
    b.attrs.typeSim=collider;
    b.attrs.steps=3; b.attrs.skip=1;
    b.attrs.interactions.models = interactions::linear_vdw; b.attrs.weld=welded;
    b.attrs.dt=0.5; b.attrs.OMPthreads=1;
    b.attrs.G = 0;
    b.attrs.interactions.vdw.hamaker_constant = 0;
    b.attrs.interactions.linear.sliding_friction = 0;
    b.attrs.interactions.linear.rolling_friction = 0;
    b.attrs.interactions.vdw.min_effective_separation=1;
    b.attrs.interactions.linear.loading_stiffness=8; b.attrs.interactions.linear.unloading_stiffness=4;
    const double initial_separation=contact ? 2.5 : 5.0;
    for (int i=0; i<2; ++i) {
        const double sign=i==0 ? 1 : -1;
        b.R[i]=b.m[i]=1; b.moi[i]=0.4;
        b.group[i]=i;
        b.pos[i]={i*initial_separation,0,0};
        b.vel[i]={sign*0.25,0,0}; b.w[i]={0,0,0};
        b.acc[i]={sign*2,0,0}; b.aacc[i]={0,0,2};
        b.velh[i]=b.wh[i]={99,99,99};
    }
    b.distances[0]=initial_separation;
    if (welded) {
        b.allocate_weld_group(2);
        b.init_weld_vectors();
        // One sphere per body isolates force reduction from shape/torque effects.
        for (int i=0; i<2; ++i) {
            b.rigid.acc[i]=b.acc[i];
            b.rigid.aacc[i]=b.aacc[i];
        }
    }
    b.init_data(0);
    const int width=b.data->getWidth("simData");
    const int single_width=b.data->getSingleWidth("simData");
    b.buffers.particles.assign(3*width,-99);
    b.buffers.energy.assign(3*b.data->getWidth("energy"),-88);
    b.attrs.num_writes=1;
    b.attrs.simTimeElapsed=0.125;
    b.PE=5; b.KE=10;
    b.mom={1,2,3}; b.ang_mom={4,5,6};

    simulation_runner::step(b,7,record);

    // Initial accelerations give half-step vx=+/-0.75 and wz=0.5.
    // The centers each move 0.375 BEFORE forces are evaluated.
    // Contact: new gap=1.75, overlap=0.25, force=kin*overlap/2=1.
    // Completing the step gives vx=+/-0.5; the separated case stays at +/-0.75.
    const double speed=contact ? 0.5 : 0.75;
    for (int i=0; i<2; ++i) {
        const double sign=i==0 ? 1 : -1;
        const double x=i==0 ? 0.375 : initial_separation-0.375;
        near(b.pos[i],{x,0,0});
        near(b.velh[i],{sign*0.75,0,0}); near(b.wh[i],{0,0,0.5});
        near(b.vel[i],{sign*speed,0,0}); near(b.w[i],{0,0,0.5});
        near(b.acc[i],{contact ? -sign : 0,0,0});
        near(b.aacc[i],{0,0,0});
        if (welded) {
            near(b.rigid.pos[i],b.pos[i]); near(b.rigid.vel[i],b.vel[i]);
            near(b.rigid.acc[i],b.acc[i]); near(b.rigid.w[i],b.w[i]);
            near(b.rigid.aacc[i],{0,0,0});
        }
        if (record) {
            const int start=width+i*single_width;
            const double row[]={x,0,0,0,0,0.5,0.5,sign*speed,0,0,double(i)};
            for (int k=0; k<11; ++k) near(b.buffers.particles[start+k],row[k]);
        }
    }
    near(b.distances[0],initial_separation-0.75);
    // Diagnostics accumulate only on recording steps, using completed velocities.
    near(b.PE,5+(record && contact ? 0.25 : 0));
    near(b.KE,10+(record ? speed*speed+0.1 : 0));
    near(b.mom,{1,2,3});
    near(b.ang_mom,{4,5,record ? 6.4 : 6});
    assert(b.attrs.num_writes==(record ? 2 : 1));
    for (int i=0; i<3*width; ++i)
        if (!record || i<width || i>=2*width) near(b.buffers.particles[i],-99);
    for (double v : b.buffers.energy) near(v,-88);
    near(b.attrs.simTimeElapsed,0.125);
    near(b.attrs.dt,0.5);
    assert(b.attrs.steps==3 && b.attrs.skip==1);
    b.freeMemory();
}
}
int main(int argc, char** argv)
{
    assert(argc==2);
    std::cout << "==============STARTING CPU STEP COORDINATION TESTS==============\n";
    int fixture=0;
    for (bool welded : {false,true})
        for (bool contact : {false,true})
            for (bool record : {false,true})
                for (bool direct : {false,true})
                    run_case(std::string(argv[1])+"/case_"+std::to_string(fixture++),
                             welded,contact,record,direct);
    std::cout << "CPU step ordering, force reduction, and recording checks passed.\n";
    std::cout << "==============END CPU STEP COORDINATION TESTS==============\n\n";
}
