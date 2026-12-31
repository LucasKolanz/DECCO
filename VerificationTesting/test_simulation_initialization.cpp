// Shared setup-stage regression fixtures; no files or simulation timesteps.
#include "../Collider/ball_group.hpp"
#include "../Collider/simulation_initialization.hpp"
#include "../Collider/interactions/interaction_initialization.hpp"
#include "../Collider/interactions/interaction_validation.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>

namespace {
void near(double actual, double expected)
{
    assert(std::isfinite(actual));
    assert(std::abs(actual-expected) <= 1e-12*std::max(1.0,std::abs(expected)));
}
void near(const vec3& actual, const vec3& expected)
{
    for (int k=0; k<3; ++k) near(actual[k],expected[k]);
}
void setup(Ball_group& b, bool jkr, bool welded)
{
    b.attrs.interactions.models = jkr ? interactions::wada : interactions::linear_vdw;
    b.attrs.weld=welded;
    b.attrs.G = 0;
    b.attrs.interactions.vdw.hamaker_constant = 0;
    b.attrs.interactions.linear.sliding_friction = 0;
    b.attrs.interactions.linear.rolling_friction = 0;
    b.attrs.interactions.linear.loading_stiffness=8;
    b.attrs.interactions.vdw.min_effective_separation=1;
    b.attrs.dt=0.125;
    b.attrs.skip=2;
    b.attrs.steps=10;
    b.attrs.num_writes=7;
    b.attrs.simTimeElapsed=0.25;
    b.KE=10; b.PE=5;
    b.mom={1,0,0}; b.ang_mom={0,1,0};
    b.buffers.particles.assign(12,-99);
    b.buffers.energy.assign(6,-88);
    for (int i=0; i<b.attrs.num_particles; ++i) {
        b.R[i]=b.m[i]=1;
        b.moi[i]=0.4;
        b.group[i]=i;
        b.pos[i]={3.0+3*i,0,0};
        b.vel[i]=b.w[i]={0,0,0};
        b.velh[i]={10,20,30}; b.wh[i]={40,50,60};
        b.acc[i]=b.aacc[i]={99,99,99};
    }
    if (welded) b.allocate_weld_group(b.attrs.num_particles);
}
void unchanged_output(const Ball_group& b)
{
    assert(b.attrs.num_writes==7);
    near(b.attrs.simTimeElapsed,0.25);
    near(b.attrs.dt,0.125);
    assert(b.attrs.skip==2 && b.attrs.steps==10);
    assert(std::all_of(b.buffers.particles.begin(),b.buffers.particles.end(),[](double v){return v==-99;}));
    assert(std::all_of(b.buffers.energy.begin(),b.buffers.energy.end(),[](double v){return v==-88;}));
    for (int i=0; i<b.attrs.num_particles; ++i) {
        near(b.velh[i],{10,20,30});
        near(b.wh[i],{40,50,60});
    }
}
void centered_setup(bool jkr, bool welded)
{
    Ball_group b(2, jkr ? interactions::wada : interactions::linear_vdw);
    setup(b,jkr,welded);
    b.m[0]=2; b.moi[0]=0.8;
    b.attrs.m_total=3; // Initial COM=(4,0,0).
    b.vel[0]={0,1,0};
    b.distances[0]=-99;
    if (jkr) {
        b.JKRpropertiesInit(quartz);
        b.JKRreducedInit();
        b.attrs.interactions.vdw.hamaker_constant=6; // JKR's separated-particle branch must not use VDW attraction.
        b.wada.n_hats[0]=b.wada.n_hats[1]={9,9,9};
    }
    b.simInit_cond_and_center();
    near(b.pos[0],{-1,0,0}); near(b.pos[1],{2,0,0});
    near(b.getCOM(),{0,0,0});
    near(b.KE,11); near(b.PE,5);
    near(b.mom,{1,2,0});
    // Centering must precede angular-momentum evaluation: contribution is -2z,
    // whereas evaluating at the original positions would give +6z.
    near(b.ang_mom,{0,1,-2});
    for (int i=0; i<2; ++i) {
        near(b.acc[i],{0,0,0}); near(b.aacc[i],{0,0,0});
    }
    if (jkr) {
        near(b.distances[0],-99);
        for (int i=0; i<2; ++i)
            for (int k=0; k<3; ++k) assert(std::isnan(b.wada.n_hats[i][k]));
    } else near(b.distances[0],3);
    if (welded) {
        near(b.rigid.pos[0],{-1,0,0}); near(b.rigid.pos[1],{2,0,0});
        near(b.rigid.mass[0],2); near(b.rigid.mass[1],1);
        near(b.rigid.vel[0],{0,1,0}); near(b.rigid.vel[1],{0,0,0});
        near(b.rigid.acc[0],{0,0,0}); near(b.rigid.acc[1],{0,0,0});
    }
    simulation_initialization::simInit_cond_and_center(b);
    near(b.KE,12); near(b.PE,5);
    near(b.mom,{1,4,0}); near(b.ang_mom,{0,1,-4});
    b.simInit_cond_and_center();
    near(b.KE,13); near(b.ang_mom,{0,1,-6});
    unchanged_output(b);
    b.freeMemory();
}
template<class Function>
void rejects_setup(Function fn)
{
    try { fn(); }
    catch (const std::logic_error&) { return; }
    assert(false && "Expected invalid interaction setup");
}

void parameter_boundaries()
{
    using namespace interactions;
    Ball_group group(2, linear_vdw);
    auto& params = group.attrs.interactions;
    auto& l = params.linear;
    l.sliding_friction = l.rolling_friction = l.coefficient_of_restitution = 0;
    l.stiffness_prefactor = l.loading_stiffness = l.unloading_stiffness = 1;
    l.max_overlap_fraction = 0.1;
    params.vdw = {0.0, 0.01};
    validate_stage(group);

    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (double* field : {&l.sliding_friction, &l.rolling_friction, &l.coefficient_of_restitution,
                          &l.stiffness_prefactor, &l.max_overlap_fraction, &params.vdw.hamaker_constant,
                          &params.vdw.min_effective_separation}) {
        const double saved = *field;
        for (double invalid : {-1.0, nan, inf}) {
            *field = invalid;
            rejects_setup([&] { validate_settings(group.attrs); });
        }
        *field = saved;
    }
    l.max_overlap_fraction = 0;
    rejects_setup([&] { validate_settings(group.attrs); });
    l.max_overlap_fraction = 0.1;

    // Calibration can still be pending at configuration time, but not at stage entry.
    for (double* field : {&l.loading_stiffness, &l.unloading_stiffness}) {
        for (double invalid : {-1.0, nan, inf}) {
            *field = invalid;
            validate_settings(group.attrs);
            rejects_setup([&] { validate_stage(group); });
        }
        *field = 1;
    }
    validate_stage(group);
}

void model_setup()
{
    using namespace interactions;
    validate_execution(linear_none, false, Backend::Cpu);
    validate_execution(linear_none, true, Backend::Cpu);
    rejects_setup([] { validate_execution(linear_none, false, Backend::Gpu); });
    validate_execution(linear_vdw, false, Backend::Gpu);
    validate_execution(linear_vdw, true, Backend::Cpu);
    validate_execution(wada, false, Backend::Cpu);
    rejects_setup([] { validate_execution(wada, true, Backend::Cpu); });
    rejects_setup([] { validate_execution(wada, false, Backend::Gpu); });
    rejects_setup([] { validate_execution(linear_vdw, true, Backend::Gpu); });

    Ball_group seed(1, wada);
    initialize_existing(seed);
    validate_storage(seed);
    rejects_setup([&] { seed.updateDTK(1.0); });

    Ball_group group(2, linear_vdw);
    group.attrs.interactions.models = wada;
    group.attrs.interactions.wada.material = quartz;
    rejects_setup([&] { validate_storage(group); });
    group.R[0] = 2;
    group.R[1] = 3;
    group.m[0] = 7;
    initialize_material(group);
    rejects_setup([&] { validate_wada_timestep(group); });
    initialize_pairs(group);
    validate_wada_timestep(group);
    // A correctly sized array alone does not make calibration safe.
    for (double* field : {&group.wada.a0[0], &group.wada.reducedR[0],
                          &group.wada.reducedGamma[0], &group.m[0]}) {
        const double saved = *field;
        for (double invalid : {0.0, -1.0, std::numeric_limits<double>::infinity(),
                               std::numeric_limits<double>::quiet_NaN()}) {
            *field = invalid;
            rejects_setup([&] { validate_wada_timestep(group); });
        }
        *field = saved;
    }
    validate_wada_timestep(group);
    near(group.wada.reducedR[0], 1.2);
    near(group.m[0], 7);
    group.wada.n_hats.pop_back();
    rejects_setup([&] { validate_storage(group); });
}

void single_particle(bool jkr)
{
    Ball_group b(1, jkr ? interactions::wada : interactions::linear_vdw);
    setup(b,jkr,false);
    b.attrs.m_total=1;
    b.pos[0]={2,0,0}; b.vel[0]={0,2,0}; b.w[0]={0,0,3};
    b.simInit_cond_and_center();
    near(b.pos[0],{2,0,0}); // Existing single-particle exception: no centering.
    near(b.KE,13.8); near(b.PE,5);
    near(b.mom,{1,2,0}); near(b.ang_mom,{0,1,5.2});
    near(b.acc[0],{0,0,0}); near(b.aacc[0],{0,0,0});
    unchanged_output(b);
    b.freeMemory();
}
}
int main()
{
    parameter_boundaries();
    model_setup();
    centered_setup(false,false);
    centered_setup(false,true);
    centered_setup(true,false);
    single_particle(false);
    single_particle(true);
    std::cout << "Simulation initialization checks passed.\n";
}
