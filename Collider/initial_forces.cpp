// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "interactions/wada_contact.hpp"
#include "interactions/linear_hysteretic.hpp"
#include "interactions/van_der_waals.hpp"
#include "interactions/interaction_validation.hpp"
#include "initial_forces.hpp"
#include "ball_group.hpp"
#include <cmath>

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
            const int e = static_cast<int>(A * (A - 1) * 0.5) + B;
            const vec3 ab = state.pos[B] - state.pos[A];
            const double dist = ab.norm();
            const double overlap = state.R[A] + state.R[B] - dist;
            const auto contact = interactions::wada_contact::evaluate<true>(
                state.wada, A, B, e, ab, dist, overlap, state.R, state.m,
                state.vel, state.w, 0.0, 0, true, state.PE);
            if (contact.active) {
                state.aacc[A] += contact.torque_a / state.moi[A];
                state.aacc[B] += contact.torque_b / state.moi[B];
            }
            state.acc[A] += contact.force_a / state.m[A];
            state.acc[B] += contact.force_b / state.m[B];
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
