// Analytic initialization fixtures. No simulation timesteps are executed.
#include "../Collider/ball_group.hpp"
#include "../Collider/particle_initialization.hpp"
#include "../utilities/random_engine.hpp"
#include "../utilities/random_sampling.hpp"
#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

static void near(double a, double b)
{
    assert(std::isfinite(a));
    assert(std::abs(a-b) <= 1e-12*std::max(std::abs(b),1e-30));
}
static void near(const vec3& a, const vec3& b)
{
    near(a.x,b.x); near(a.y,b.y); near(a.z,b.z);
}
static void configure(Ball_group& b, bool jkr)
{
    b.attrs.interactions.models = jkr ? interactions::wada : interactions::linear_vdw; b.attrs.weld=false;
    b.attrs.radiiDistribution=constant; b.attrs.scaleBalls=1e-5;
    b.attrs.density=2.25; b.attrs.interactions.wada.material=quartz;
    b.attrs.genBalls=2; b.attrs.spaceRange=1e-2;
    b.attrs.spaceRangeIncrement=1e-2; b.attrs.attempts=10;
    b.attrs.v_custom=1; b.attrs.interactions.linear.coefficient_of_restitution=0.4; b.attrs.interactions.linear.sliding_friction=0.1;
}
static void generation(bool jkr, int n)
{
    Ball_group b;
    configure(b,jkr);
    // Even one/two-particle seeds consume n initial random positions before
    // their special placements overwrite them. Preserve that RNG ordering.
    random_engine::seed_generators(101);
    for (int i=0; i<n; ++i) random_sampling::rand_vec3(b.attrs.spaceRange);
    const vec3 expected_next=random_sampling::rand_vec3(1);
    random_engine::seed_generators(101);
    b.generate_ball_field(n);
    near(random_sampling::rand_vec3(1),expected_next);
    assert(b.attrs.num_particles==n);
    for (int i=0; i<n; ++i) {
        near(b.R[i],1e-5);
        const double rho=jkr ? b.wada.density[i] : 2.25;
        near(b.m[i],rho*4*pi/3*1e-15);
        near(b.moi[i],0.4*b.m[i]*1e-10);
        near(b.w[i],{0,0,0});
    }
    near(b.attrs.m_total,n*b.m[0]);
    near(b.attrs.r_min,1e-5); near(b.attrs.r_max,1e-5);
    if (n==1) {
        near(b.pos[0],{0,1e-5,0});
    } else {
        const double y=jkr ? 1e-5-1.01e-8 : 1e-5+1.01e-6;
        near(b.pos[0],{0,y,0}); near(b.pos[1],{0,-y,0});
        near(b.vel[0],{0,jkr ? -0.1 : 0,0});
        near(b.vel[1],{0,jkr ? 0.1 : 0,0});
        if (jkr) {
            near(b.wada.reducedR[0],5e-6);
            assert(std::isfinite(b.wada.a0[0]) && b.wada.a0[0]>0);
        }
    }
    b.freeMemory();
}
int main()
{
    generation(false,1); generation(false,2); generation(true,2);
    for (bool jkr : {false,true}) {
        Ball_group b(2, jkr ? interactions::wada : interactions::linear_vdw);
        configure(b,jkr);
        b.R[0]=1; b.R[1]=2;
        if (jkr) { b.wada.density[0]=2; b.wada.density[1]=5; }
        b.setMass();
        near(b.m[0],(jkr ? 2 : 2.25)*4*pi/3);
        near(b.m[1],(jkr ? 5 : 2.25)*32*pi/3);
        // Preserve genBalls guard: the second seed is left untouched.
        b.attrs.genBalls=1; b.pos[1]={8,9,10}; b.vel[1]={11,12,13};
        b.placeBalls(2);
        near(b.pos[1],{8,9,10}); near(b.vel[1],{11,12,13});
        b.freeMemory();
    }
    Ball_group b(3, interactions::linear_vdw);
    configure(b,false);
    // Constant radii do not consume random draws.
    random_engine::seed_generators(21); const vec3 expected_next=random_sampling::rand_vec3(1);
    random_engine::seed_generators(21); b.setRadii(); near(random_sampling::rand_vec3(1),expected_next);
    for (int i=0; i<3; ++i) near(b.R[i],1e-5);
    // Exercise seeded lognormal radius assignment at a well-scaled test radius.
    b.attrs.radiiDistribution=logNorm; b.attrs.scaleBalls=1; b.attrs.lnSigma=0.2;
    random_engine::seed_generators(21); b.setRadii();
    const std::vector<double> radii(b.R,b.R+3);
    random_engine::seed_generators(21); particle_initialization::setRadii(b);
    for (int i=0; i<3; ++i) { assert(b.R[i]>0); near(b.R[i],radii[i]); }
    b.attrs.radiiDistribution=constant; b.attrs.scaleBalls=1e-5;
    b.setRadii(); b.setMass(); b.getMass();
    b.pos[0]={0,0,0}; b.pos[1]={0,0,0}; b.pos[2]={0.005,0,0};
    random_engine::seed_generators(101); b.placeBalls(3);
    for (int i=0; i<3; ++i)
        for (int j=i+1; j<3; ++j)
            assert((b.pos[i]-b.pos[j]).norm()>=b.R[i]+b.R[j]);
    const std::vector<vec3> positions(b.pos,b.pos+3);
    random_engine::seed_generators(21); b.placeBalls(3); // Already separated: no moves or RNG draws.
    near(random_sampling::rand_vec3(1),expected_next);
    for (int i=0; i<3; ++i) near(b.pos[i],positions[i]);
    b.freeMemory();
    std::cout << "Particle initialization checks passed.\n";
}
