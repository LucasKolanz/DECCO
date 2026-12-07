// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "jkr_initialization.hpp"
#include "ball_group.hpp"
#include "../utilities/MPI_utilities.hpp"
#include <cmath>
#include <iostream>

void jkr_initialization::JKRpropertiesInit(Ball_group& state, const materials mat_enum)
{
    material_properties mat;
    if (mat_enum == amorphousCarbon)
    {
        mat = aCarbon_mat;
    }
    else if (mat_enum == quartz)
    {
        mat = quartz_mat;
    }
    else//(mat != aCarbon_mat && mat != quartz_mat)
    {
        MPIsafe_print(std::cerr,"ERROR in JKRpropertiesInit, material not implimented.\n");
        MPIsafe_exit(-1);
    }

    for (int i = 0; i < state.attrs.num_particles; ++i)
    {
        state.nu[i] = mat.poissonRatio;
        state.E[i] = mat.youngsModulus;
        state.gamma[i] = mat.surfaceEnergyperUnitArea;
        state.density[i] = mat.density;
        state.G[i] = mat.shearModulus;
    }
}

void jkr_initialization::JKRreducedInit(Ball_group& state)
{
    for (int A = 1; A < state.attrs.num_particles; A++)  // cuda
    {
        // DONT DO ANYTHING HERE. A STARTS AT 1.
        for (int B = 0; B < A; B++)
        {
            int e = static_cast<int>(A * (A - 1) * .5) + B;  // a^2-a is always even, so this works.

            state.reducedE[e] = 1.0/( ((1.0-state.nu[A]*state.nu[A])/state.E[A]) + ((1.0-state.nu[B]*state.nu[B])/state.E[B]) );
            state.reducedG[e] = 1.0/(1.0/state.G[A] + 1.0/state.G[B]);
            state.reducedGstar[e] = 1.0/((2.0-state.nu[A])/state.G[A] + (2.0-state.nu[B])/state.G[B]);
            state.reducedR[e] = 1.0/(1.0/state.R[A] + 1.0/state.R[B]);
            state.reducedGamma[e] = state.gamma[A] + state.gamma[B];// - 2*gamma_ab; add this term in for different surface energies. need to find gamma_ab (interface energy) for the different materials
            state.a0[e] = std::pow(9.0*pi*state.reducedGamma[e]*state.reducedR[e]*state.reducedR[e]/state.reducedE[e],1.0/3.0);
        }
    }
}
