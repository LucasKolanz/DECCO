// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "particle_initialization.hpp"
#include "ball_group.hpp"
#include "../utilities/random_sampling.hpp"
#include "../utilities/formatting.hpp"
#include <cmath>
#include <iostream>
#include <string>

void particle_initialization::generate_ball_field(Ball_group& state, const int nBalls)
{
    MPIsafe_print(std::cerr,"CLUSTER FORMATION (with "+std::to_string(nBalls)+" balls)\n");

    //Order matters in this block a lot
    state.allocate_group(nBalls);
    if (state.attrs.JKR)
    {
        state.allocate_group_JKR(nBalls);
        state.JKRpropertiesInit(state.attrs.material);
        state.setRadii();
        state.setMass();
        state.JKRreducedInit();
    }
    else
    {
        state.setRadii();
        state.setMass();
    }


    state.sphereInit();

    state.calc_helpfuls();

    state.attrs.output_prefix = std::to_string(nBalls)
        + "_R" + formatting::scientific(state.getRadius(state.getCOM()))
        + "_v" + formatting::scientific(state.attrs.v_custom)
        + "_cor" + formatting::decimal_prefix(sqrtf(state.attrs.cor), 4)
        + "_mu" + formatting::decimal_prefix(state.attrs.u_s, 3)
        + "_rho" + formatting::decimal_prefix(state.attrs.density, 4);


}

void particle_initialization::sphereInit(Ball_group& state)
{
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) {
        // setRadii(Ball);
        // setMass(Ball);
        // m[Ball] = attrs.density * 4. / 3. * 3.14159 * std::pow(R[Ball], 3);
        state.moi[Ball] = .4 * state.m[Ball] * state.R[Ball] * state.R[Ball];
        state.w[Ball] = {0, 0, 0};
        state.pos[Ball] = random_sampling::rand_vec3(state.attrs.spaceRange);
    }

    state.attrs.m_total = state.getMass();

    state.placeBalls(state.attrs.num_particles);
}

void particle_initialization::setRadii(Ball_group& state)
{
    for (int i = 0; i < state.attrs.num_particles; ++i)
    {
        if (state.attrs.radiiDistribution == constant)
        {
            state.R[i] = state.attrs.scaleBalls;
        }
        else
        {
            state.R[i] = random_sampling::lognorm_dist(state.attrs.scaleBalls*std::exp(-5.0*std::pow(state.attrs.lnSigma,2)/2.0),state.attrs.lnSigma);
        }
    }

}

void particle_initialization::setMass(Ball_group& state)
{
    for (int i = 0; i < state.attrs.num_particles; ++i)
    {
        if (state.attrs.JKR)
        {
            state.m[i] = state.density[i] * 4. / 3. * pi * std::pow(state.R[i], 3);
        }
        else
        {
            state.m[i] = state.attrs.density * 4. / 3. * pi * std::pow(state.R[i], 3);
        }
    }
}

void particle_initialization::placeBalls(Ball_group& state, const int nBalls)
{
    // Generate non-overlapping spherical particle field:
    int collisionDetected = 0;
    int oldCollisions = nBalls;

    if (nBalls == 1)
    {
        state.pos[0] = {0,1e-5,0};
    }
    else if (nBalls == 2)
    {
        if (state.attrs.JKR)
        {
            state.pos[0] = {0, state.R[0]-1.01e-8, 0};
            state.vel[0] = {0, -0.1, 0};
            if (state.attrs.genBalls > 1)
            {
                state.pos[1] = {0, -(state.R[1]-1.01e-8), 0};
                state.vel[1] = {0, 0.1, 0};

            }
        }
        else
        {
            state.pos[0] = {0, state.R[0]+1.01e-6, 0};
            state.vel[0] = {0, 0, 0};
            if (state.attrs.genBalls > 1)
            {
                state.pos[1] = {0, -(state.R[1]+1.01e-6), 0};
                state.vel[1] = {0, 0, 0};

            }
        }
    }
    else if (nBalls > 2)
    {
        for (int failed = 0; failed < state.attrs.attempts; failed++) {
            for (int A = 0; A < nBalls; A++) {
                for (int B = A + 1; B < nBalls; B++) {
                    // Check for Ball overlap.
                    const double dist = (state.pos[A] - state.pos[B]).norm();
                    const double sumRaRb = state.R[A] + state.R[B];
                    const double overlap = dist - sumRaRb;
                    if (overlap < 0) {
                        collisionDetected += 1;
                        // Move the other ball:
                        state.pos[B] = random_sampling::rand_vec3(state.attrs.spaceRange);
                    }
                }
            }
            if (collisionDetected < oldCollisions) {
                oldCollisions = collisionDetected;
                MPIsafe_print(std::cerr,"Collisions: "+std::to_string(collisionDetected)+'\n');
            }
            if (collisionDetected == 0) {
                MPIsafe_print(std::cerr,"Success!\n");
                break;
            }
            if (failed == state.attrs.attempts - 1 ||
                collisionDetected >
                    static_cast<int>(
                        1.5 *
                        static_cast<double>(
                            nBalls)))  // Added the second part to speed up spatial constraint increase when
                                       // there are clearly too many collisions for the space to be feasible.
            {

                std::string message("Failed "+std::to_string(state.attrs.spaceRange)+". Increasing range "+std::to_string(state.attrs.spaceRangeIncrement)+"cm^3.\n");
                MPIsafe_print(std::cerr,message);
                state.attrs.spaceRange += state.attrs.spaceRangeIncrement;
                failed = 0;
                for (int Ball = 0; Ball < nBalls; Ball++) {
                    state.pos[Ball] = random_sampling::rand_vec3(
                        state.attrs.spaceRange);  // Each time we fail and increase range, redistribute all balls randomly
                                      // so we don't end up with big balls near mid and small balls outside.
                }
            }
            collisionDetected = 0;
        }

        std::string message("Final spacerange: " + formatting::scientific(state.attrs.spaceRange, 6)+'\n' +
                            "Initial Radius: "+formatting::scientific(state.getRadius(state.getCOM()), 6)+'\n' +
                            "Mass: "+formatting::scientific(state.attrs.m_total, 6)+'\n');
        MPIsafe_print(std::cerr,message);
    }
}

