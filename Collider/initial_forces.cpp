// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "interactions/linear_hysteretic.hpp"
#include "interactions/van_der_waals.hpp"
#include "interactions/interaction_validation.hpp"
#include "initial_forces.hpp"
#include "ball_group.hpp"
#include "../utilities/MPI_utilities.hpp"
#include "../utilities/formatting.hpp"
#include <cmath>
#include <iostream>
#include <limits>

void initial_forces::init_conditions_JKR(Ball_group& state)
{
    if (!state.attrs.interactions.models.uses_wada())
        throw std::logic_error("JKR force initialization requires Wada storage");
    interactions::validate_execution(state.attrs.interactions.models, state.attrs.weld);
    interactions::validate_storage(state);

    for (int i = 0; i < state.attrs.num_particles; ++i)
    {
        state.acc[i] = {0.0,0.0,0.0};
        state.aacc[i] = {0.0,0.0,0.0};
    }

    for (int A = 1; A < state.attrs.num_particles; A++)  // cuda
    {
        // DONT DO ANYTHING HERE. A STARTS AT 1.
        for (int B = 0; B < A; B++)
        {
            const double sumRaRb = state.R[A] + state.R[B];
            const vec3 rVecab = state.pos[B] - state.pos[A];  // Vector from a to b.
            const vec3 rVecba = -rVecab;
            const double dist = (rVecab).norm();

            // Check for collision between Ball and otherBall:
            double overlap = sumRaRb - dist;

            vec3 totalForceA{0, 0, 0};
            vec3 totalForceB{0, 0, 0};

            int e = static_cast<int>(A * (A - 1) * .5) + B;  // a^2-a is always even, so this works.

            const double alpha = 2*pi*state.wada.reducedGamma[e]*state.wada.reducedR[e]*state.wada.reducedR[e] * (1/state.wada.reducedE[e]);
            const double beta = pow((4*state.wada.reducedR[e]*(1.0/3.0)),3);

            if (overlap > 0) //overlapping
            {
                const double dist_reciprocal = 1.0/dist;
                const vec3 n_c = rVecba*dist_reciprocal;
                //set contact pointers. This should only be done unconditionally like this in init_conditions_JKR
                // n_hats[2*e] = worldToLocal(Eu0[A],Eu[A],-n_c);
                // n_hats[2*e+1] = worldToLocal(Eu0[B],Eu[B],n_c);
                state.wada.n_hats[2*e] = state.wada.q[A].worldToLocal(-n_c);
                state.wada.n_hats[2*e+1] = state.wada.q[B].worldToLocal(n_c);

                const vec3 nA = state.wada.q[A].localToWorld(state.wada.n_hats[2*e]);
                const vec3 nB = state.wada.q[B].localToWorld(state.wada.n_hats[2*e+1]);

                //normal
                const double lambda = std::cbrt(alpha/2.0 + sqrt(alpha*alpha/4 + beta*overlap*overlap*overlap))\
                                +std::cbrt(alpha/2.0 - sqrt(alpha*alpha/4 + beta*overlap*overlap*overlap));


                const double contactRadius = 0.5*sqrt(alpha/lambda) + 0.5*sqrt(2.0*sqrt(alpha*lambda) - lambda*lambda);
                // std::cout<<"contactRadius: "<<contactRadius<<std::endl;
                // a_store[e] = contactRadius;
                // loading_flag[e] = true;

                const double JKRForce = 4*state.wada.reducedE[e]*contactRadius*contactRadius*contactRadius * (1.0/(3.0*state.wada.reducedR[e]))\
                                        -4*sqrt(pi*state.wada.reducedE[e]*(state.wada.reducedGamma[e])/2.0)*sqrt(contactRadius)*contactRadius;

                const double reduced_mass = (state.m[A]*state.m[B])/(state.m[A]+state.m[B]);
                const double kt = 2*state.wada.reducedE[e]*contactRadius;
                constexpr double normViscConst = WadaParameters::initial_normal_damping_ratio;
                const double relativeVelocity = (state.vel[B] - state.vel[A]).dot((rVecab)/rVecab.norm());
                const double dampingForceA = -2.0*normViscConst*sqrt(reduced_mass*kt) * relativeVelocity;

                const vec3 normalForceA = (JKRForce + dampingForceA)*n_c;

                totalForceA += normalForceA;
                totalForceB -= normalForceA;

                vec3 totalTorqueA{0, 0, 0};
                vec3 totalTorqueB{0, 0, 0};

                //sliding
                const vec3 slidingDisp0 = state.R[A]*nA - state.R[B]*nB + (sumRaRb)*n_c;
                const vec3 slidingDisp = slidingDisp0 - (slidingDisp0.dot(n_c))*n_c;
                const double ks = 8.0*state.wada.a0[e]*state.wada.reducedGstar[e];
                const vec3 slidingForceA = -ks*slidingDisp*(state.R[A] + state.R[B] - slidingDisp0.dot(n_c))*dist_reciprocal;

                //////////////////////////////////////////////////////////////////////////////////////////
                //Verify this conserves conserved quantities
                const vec3 slidingForceB = -1.0*slidingForceA;
                const vec3 slidingTorqueA = -state.R[A]*ks*nA.cross(slidingDisp);
                const vec3 slidingTorqueB = state.R[B]*ks*nB.cross(slidingDisp);

                //I changed the sign of these because I think there was a mistake in Wada 2007 equation 19
                const vec3 internalTorqueA = -(slidingForceA.cross((state.pos[A]-state.pos[B])/2.0));
                const vec3 internalTorqueB = -(slidingForceB.cross((state.pos[B]-state.pos[A])/2.0));

                if ((slidingTorqueA+slidingTorqueB+internalTorqueA+internalTorqueB).norm() > 1e-10)
                {
                    MPIsafe_print(std::cerr,"ERROR: sliding degrees of freedom not conserved in init_conditions_JKR.");
                    MPIsafe_print(std::cerr,"(slidingTorqueA) = "+formatting::scientific(slidingTorqueA)+"\n");
                    MPIsafe_print(std::cerr,"(slidingTorqueB) = "+formatting::scientific(slidingTorqueB)+"\n");
                    MPIsafe_print(std::cerr,"(internalTorqueA) = "+formatting::scientific(internalTorqueA)+"\n");
                    MPIsafe_print(std::cerr,"(internalTorqueB) = "+formatting::scientific(internalTorqueB)+"\n");
                    MPIsafe_exit(-1);
                }
                //////////////////////////////////////////////////////////////////////////////////////////

                totalForceA += slidingForceA;
                totalForceB += slidingForceB;

                totalTorqueA += slidingTorqueA;
                totalTorqueB += slidingTorqueB;

                //rolling
                const vec3 rollingDisp = state.wada.reducedR[e]*(nA + nB);
                constexpr double critRollingDisp = WadaParameters::critical_rolling_displacement;
                if (critRollingDisp < rollingDisp.norm())
                {
                    std::cerr<<"ROLLING DISP GREATER THAN CRIT DISP in init_conditions_JKR"<<std::endl;
                    std::cerr<<"crit disp: "<<critRollingDisp<<std::endl;
                    std::cerr<<"your disp: "<<rollingDisp<<std::endl;
                    MPIsafe_exit(-1);

                }

                const double kr = 12.0*pi*state.wada.reducedGamma[e];
                const vec3 rollingTorqueA = -state.wada.reducedR[e]*kr*nA.cross(rollingDisp);
                const vec3 rollingTorqueB = -state.wada.reducedR[e]*kr*nB.cross(rollingDisp);

                totalTorqueA += rollingTorqueA;
                totalTorqueB += rollingTorqueB; //(SHOULD ROLLINGDISP BE NEGATIVE??)

                //////////////////////////////////////////////////////////////////////////////////////////
                //Verify this conserves conserved quantities
                if ((rollingTorqueA+rollingTorqueB).norm() > 1e-10)
                {
                    MPIsafe_print(std::cerr,"ERROR: Rolling forces and torques are not conserved in init_conditions_JKR.\n");
                    MPIsafe_print(std::cerr,"(rollingTorqueA+rollingTorqueB).norm() = "+std::to_string((rollingTorqueA+rollingTorqueB).norm())+'\n');
                    MPIsafe_print(std::cerr,"rollingTorqueA = "+formatting::scientific(rollingTorqueA)+'\n');
                    MPIsafe_print(std::cerr,"rollingTorqueB = "+formatting::scientific(rollingTorqueB)+'\n');
                    MPIsafe_exit(-1);
                }
                //////////////////////////////////////////////////////////////////////////////////////////
                state.aacc[A] += totalTorqueA / state.moi[A];
                state.aacc[B] += totalTorqueB / state.moi[B];

                //JKR sliding PE
                state.PE += 0.5*ks*slidingDisp.dot(slidingDisp);

                //JKR rolling PE
                state.PE += 0.5*kr*rollingDisp.dot(rollingDisp);

                //JKR normal PE
                state.PE += 8.0*state.wada.reducedE[e]*std::pow(contactRadius,5)*(1.0/(15.0*state.wada.reducedR[e]*state.wada.reducedR[e])) \
                        - 8.0*std::sqrt(pi*state.wada.reducedGamma[e]*state.wada.reducedE[e])*std::pow(contactRadius,3.5)*(1/(3.0*state.wada.reducedR[e])) \
                        + 2.0*pi*state.wada.reducedGamma[e]*contactRadius*contactRadius;
            }
            else
            {
                //set contact pointers to nan if no contact
                state.wada.n_hats[2*e+1] = {std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::quiet_NaN()};
                state.wada.n_hats[2*e] = {std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::quiet_NaN()};

            }
            state.acc[A] += totalForceA / state.m[A];
            state.acc[B] += totalForceB / state.m[B];
        }
    }

    // Calc energy:
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) {
        state.KE += .5 * state.m[Ball] * state.vel[Ball].dot(state.vel[Ball]) + .5 * state.moi[Ball] * state.w[Ball].dot(state.w[Ball]);
        state.mom += state.m[Ball] * state.vel[Ball];
        state.ang_mom += state.m[Ball] * state.pos[Ball].cross(state.vel[Ball]) + state.moi[Ball] * state.w[Ball];
    }
}

void initial_forces::init_conditions(Ball_group& state)
{
    const auto& linear = state.attrs.interactions.linear;
    const auto& vdw = state.attrs.interactions.vdw;

    //Uncomment this to set each particle as its own group
    // attrs.num_groups = attrs.num_particles;
    // allocate_weld_group(attrs.num_groups);
    // for (int i = 0; i < attrs.num_particles; ++i)
    // {
    //     group[i] = i;
    // }

    if (state.attrs.weld)
    {
        state.init_weld_vectors();
    }

    for (int i = 0; i < state.attrs.num_particles; ++i)
    {
        state.acc[i] = {0.0,0.0,0.0};
        state.aacc[i] = {0.0,0.0,0.0};
    }

    // if (attrs.weld)
    // {
    //     group_vel_from_monomer();
    //     group_w_from_monomer();
    //     // weld_accelerations();
    //     // group_accs_from_monomer();
    // }


    // SECOND PASS - Check for collisions, apply forces and torques:
    for (int A = 1; A < state.attrs.num_particles; A++)  // cuda
    {
        // DONT DO ANYTHING HERE. A STARTS AT 1.
        for (int B = 0; B < A; B++) {

            if (state.attrs.weld && state.group[A] == state.group[B])
            {
                continue;
            }

            const double sumRaRb = state.R[A] + state.R[B];
            const vec3 rVecab = state.pos[B] - state.pos[A];  // Vector from a to b.
            const double dist = rVecab.norm();
            const double overlap = sumRaRb - dist;
            const int e = static_cast<int>(A * (A - 1) * 0.5) + B;
            vec3 totalForceOnA{0, 0, 0};

            if (overlap > 0) {
                const double Ra = state.R[A];
                const double Rb = state.R[B];
                const double k = linear.loading_stiffness;
                const auto contact = interactions::linear_hysteretic::evaluate(
                    linear, k, rVecab, dist, overlap, Ra, Rb,
                    state.vel[A], state.vel[B], state.w[A], state.w[B]);
                const double h = vdw.min_effective_separation;
                const vec3 attraction = interactions::vdw::initial_force(vdw, Ra, Rb, h) * rVecab.normalized();
                totalForceOnA = contact.force_a + attraction;
                state.aacc[A] += contact.torque_a / state.moi[A];
                state.aacc[B] += contact.torque_b / state.moi[B];
                state.PE += interactions::vdw::potential(vdw, Ra, Rb, h)
                      + interactions::linear_hysteretic::potential(k, overlap);
            } else  // Non-contact forces:
            {
                // Separated particles interact through van der Waals attraction.

                // Cohesion (non-contact) h must be positive or h + Ra + Rb becomes catastrophic
                // cancellation:
                double h = std::fabs(overlap);
                if (h < vdw.min_effective_separation)  // If h is closer to 0 (almost touching), use hmin.
                {
                    h = vdw.min_effective_separation;
                }
                const double Ra = state.R[A];
                const double Rb = state.R[B];
                const vec3 vdwForceOnA = interactions::vdw::initial_force(vdw, Ra, Rb, h) * rVecab.normalized();

                totalForceOnA = vdwForceOnA;

                // PE += -G * m[A] * m[B] / dist; // Gravitational

                const double U_vdw = interactions::vdw::potential(vdw, Ra, Rb, h);
                state.PE += U_vdw;  // Van Der Waals


                // todo this is part of push_apart. Not great like this.
                // For pushing apart overlappers:
                // vel[A] = { 0,0,0 };
                // vel[B] = { 0,0,0 };
            }

            // Newton's equal and opposite forces applied to acceleration of each ball:
            state.acc[A] += totalForceOnA / state.m[A];
            state.acc[B] -= totalForceOnA / state.m[B];




            // So last distance can be known for COR:
            state.distances[e] = dist;
        }
        // DONT DO ANYTHING HERE. A STARTS AT 1.
    }

    if (state.attrs.weld)
    {
        state.group_accs_from_monomer(0,false);
    }

    // Calc energy:
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) {
        state.KE += .5 * state.m[Ball] * state.vel[Ball].dot(state.vel[Ball]) + .5 * state.moi[Ball] * state.w[Ball].dot(state.w[Ball]);
        state.mom += state.m[Ball] * state.vel[Ball];
        state.ang_mom += state.m[Ball] * state.pos[Ball].cross(state.vel[Ball]) + state.moi[Ball] * state.w[Ball];
    }

}
