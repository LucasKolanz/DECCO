// Analytic material/pair initialization; no forces or simulation timesteps.
#include "../Collider/jkr_initialization.hpp"
#include "../Collider/ball_group.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>

static void near(double actual, double expected)
{
    assert(std::isfinite(actual));
    assert(std::abs(actual-expected) <= 1e-12*std::max(std::abs(expected),1e-30));
}
int main()
{
    Ball_group b(3, interactions::wada);
    b.attrs.interactions.models = interactions::wada;
    for (materials material : {quartz,amorphousCarbon}) {
        b.JKRpropertiesInit(material);
        const bool silica=material==quartz;
        for (int i=0; i<3; ++i) {
            near(b.wada.nu[i],silica ? 0.17 : 0.2);
            near(b.wada.E[i],silica ? 54e10 : 250e10);
            near(b.wada.G[i],silica ? 23.0769e10 : 1.04167e12);
            near(b.wada.gamma[i],25);
            near(b.wada.density[i],silica ? 2.6 : 2.7);
        }
    }
    // Heterogeneous analytic fixture distinguishes all three packed pair slots:
    // e=0: (1,0), e=1: (2,0), e=2: (2,1).
    const double radii[]={1,2,4}, young[]={2,6,3}, shear[]={4,12,6};
    const double poisson[]={0,0.5,0}, surface[]={1,3,7};
    for (int i=0; i<3; ++i) {
        b.R[i]=radii[i]; b.wada.E[i]=young[i]; b.wada.G[i]=shear[i];
        b.wada.nu[i]=poisson[i]; b.wada.gamma[i]=surface[i];
        b.wada.reducedE[i]=b.wada.reducedG[i]=b.wada.reducedGstar[i]=-99;
        b.wada.reducedR[i]=b.wada.reducedGamma[i]=b.wada.a0[i]=-99;
    }
    const double expectedE[]={1.6,1.2,24.0/11};
    const double expectedG[]={3,2.4,4};
    const double expectedR[]={2.0/3,0.8,4.0/3};
    const double expectedGamma[]={4,8,10};
    b.JKRreducedInit();
    std::array<std::array<double,6>,3> pairs;
    for (int e=0; e<3; ++e) {
        near(b.wada.reducedE[e],expectedE[e]);
        near(b.wada.reducedG[e],expectedG[e]);
        near(b.wada.reducedGstar[e],expectedE[e]);
        near(b.wada.reducedR[e],expectedR[e]);
        near(b.wada.reducedGamma[e],expectedGamma[e]);
        assert(b.wada.a0[e]>0);
        near(b.wada.a0[e]*b.wada.a0[e]*b.wada.a0[e],9*pi*expectedGamma[e]*expectedR[e]*expectedR[e]/expectedE[e]);
        pairs[e]={b.wada.reducedE[e],b.wada.reducedG[e],b.wada.reducedGstar[e],b.wada.reducedR[e],b.wada.reducedGamma[e],b.wada.a0[e]};
        near(b.R[e],radii[e]); near(b.wada.E[e],young[e]);
    }
    // Relabel particles: symmetric pair physics must simply permute the slots.
    std::swap(b.R[0], b.R[2]);
    for (auto* values : {&b.wada.E, &b.wada.G, &b.wada.nu, &b.wada.gamma})
        std::swap((*values)[0], (*values)[2]);
    jkr_initialization::JKRreducedInit(b);
    for (int e=0; e<3; ++e) {
        const std::array<double,6> actual={b.wada.reducedE[e],b.wada.reducedG[e],b.wada.reducedGstar[e],b.wada.reducedR[e],b.wada.reducedGamma[e],b.wada.a0[e]};
        for (int k=0; k<6; ++k) near(actual[k],pairs[2-e][k]);
    }
    // Reinitialization overwrites old pair values after radii change.
    b.R[0]=2;
    b.JKRreducedInit();
    near(b.wada.reducedR[0],1); near(b.wada.reducedR[1],2.0/3); near(b.wada.reducedR[2],2.0/3);
    b.freeMemory();

    Ball_group single(1, interactions::wada);
    single.attrs.interactions.models = interactions::wada;
    single.JKRpropertiesInit(quartz);
    single.JKRreducedInit(); // Zero pairs: no pair-array access.
    near(single.wada.density[0],2.6);
    single.freeMemory();
    std::cout << "JKR initialization checks passed.\n";
}
