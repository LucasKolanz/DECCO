/**
 * @file jkr_initialization.cpp
 * @brief Assign material constants and derive packed Wada pair properties.
 * @ingroup decco_interactions
 * @see @ref decco_contact_reference
 */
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
        state.wada.nu[i] = mat.poissonRatio;
        state.wada.E[i] = mat.youngsModulus;
        state.wada.gamma[i] = mat.surfaceEnergyperUnitArea;
        state.wada.density[i] = mat.density;
        state.wada.G[i] = mat.shearModulus;
    }
}

void jkr_initialization::JKRreducedInit(Ball_group& state)
{
    // Row zero has no predecessor. Row A holds the A pairs with B < A.
    for (int A = 1; A < state.attrs.num_particles; A++)
    {
        for (int B = 0; B < A; B++)
        {
            int e = static_cast<int>(A * (A - 1) * .5) + B;  // a^2-a is always even, so this works.

            state.wada.reducedE[e] = 1.0/( ((1.0-state.wada.nu[A]*state.wada.nu[A])/state.wada.E[A]) + ((1.0-state.wada.nu[B]*state.wada.nu[B])/state.wada.E[B]) );
            state.wada.reducedG[e] = 1.0/(1.0/state.wada.G[A] + 1.0/state.wada.G[B]);
            state.wada.reducedGstar[e] = 1.0/((2.0-state.wada.nu[A])/state.wada.G[A] + (2.0-state.wada.nu[B])/state.wada.G[B]);
            state.wada.reducedR[e] = 1.0/(1.0/state.R[A] + 1.0/state.R[B]);
            // Sum the two single-surface values. No interface correction is applied.
            state.wada.reducedGamma[e] = state.wada.gamma[A] + state.wada.gamma[B];
            state.wada.a0[e] = std::pow(9.0*pi*state.wada.reducedGamma[e]*state.wada.reducedR[e]*state.wada.reducedR[e]/state.wada.reducedE[e],1.0/3.0);
        }
    }
}
