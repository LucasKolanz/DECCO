// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "particle_initialization.hpp"
#include "ball_group.hpp"
#include "../utilities/Utils.hpp"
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

    state.attrs.output_prefix = std::to_string(nBalls) + "_R" + scientific(state.getRadius(state.getCOM())) + "_v" +
                    scientific(state.attrs.v_custom) + "_cor" + rounder(sqrtf(state.attrs.cor), 4) + "_mu" + rounder(state.attrs.u_s, 3) +
                    "_rho" + rounder(state.attrs.density, 4);


}

void particle_initialization::sphereInit(Ball_group& state)
{
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) {
        // setRadii(Ball);
        // setMass(Ball);
        // m[Ball] = attrs.density * 4. / 3. * 3.14159 * std::pow(R[Ball], 3);
        state.moi[Ball] = .4 * state.m[Ball] * state.R[Ball] * state.R[Ball];
        state.w[Ball] = {0, 0, 0};
        state.pos[Ball] = rand_vec3(state.attrs.spaceRange);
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
            state.R[i] = lognorm_dist(state.attrs.scaleBalls*std::exp(-5.0*std::pow(state.attrs.lnSigma,2)/2.0),state.attrs.lnSigma);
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
                        state.pos[B] = rand_vec3(state.attrs.spaceRange);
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
                    state.pos[Ball] = rand_vec3(
                        state.attrs.spaceRange);  // Each time we fail and increase range, redistribute all balls randomly
                                      // so we don't end up with big balls near mid and small balls outside.
                }
            }
            collisionDetected = 0;
        }

        std::string message("Final spacerange: " + dToSci(state.attrs.spaceRange)+'\n' +
                            "Initial Radius: "+dToSci(state.getRadius(state.getCOM()))+'\n' +
                            "Mass: "+dToSci(state.attrs.m_total)+'\n');
        MPIsafe_print(std::cerr,message);
    }
}

void particle_initialization::pushApart(const Ball_group& state)
{
    MPIsafe_print(std::cerr,std::string("Separating spheres - Current max overlap:\n"));
    /// Using acc array as storage for accumulated position change.
    int* counter = new int[state.attrs.num_particles];
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) {
        state.acc[Ball] = {0, 0, 0};
        counter[Ball] = 0;
    }

    double overlapMax = -1;
    const double pseudoDT = state.attrs.r_min * .1;
    int step = 0;

    while (true) {
        // if (step % 10 == 0)
        //{
        //  simDataWrite("pushApart_");
        //}

        for (int A = 0; A < state.attrs.num_particles; A++) {
            for (int B = A + 1; B < state.attrs.num_particles; B++) {
                // Check for Ball overlap.
                vec3 rVecab = state.pos[B] - state.pos[A];
                vec3 rVecba = -1 * rVecab;
                const double dist = (rVecab).norm();
                const double sumRaRb = state.R[A] + state.R[B];
                const double overlap = sumRaRb - dist;

                if (overlapMax < overlap) { overlapMax = overlap; }

                if (overlap > 0) {
                    state.acc[A] += overlap * (rVecba / dist);
                    state.acc[B] += overlap * (rVecab / dist);
                    counter[A] += 1;
                    counter[B] += 1;
                }
            }
        }

        for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) {
            if (counter[Ball] > 0) {
                state.pos[Ball] += state.acc[Ball].normalized() * pseudoDT;
                state.acc[Ball] = {0, 0, 0};
                counter[Ball] = 0;
            }
        }

        if (overlapMax > 0) {
            MPIsafe_print(std::cerr,std::string(std::to_string(overlapMax) + "                        \r"));//Why is there a \r here? Keeping until I know
        } else {
            MPIsafe_print(std::cerr,"\nSuccess!\n");
            break;
        }
        overlapMax = -1;
        step++;
    }
    delete[] counter;
}
