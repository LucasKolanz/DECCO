// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "interactions/linear_hysteretic.hpp"
#include "interactions/van_der_waals.hpp"
#include "contact_forces.hpp"
#ifndef GPU_ENABLE
#include "ball_group.hpp"
#include <cmath>
#include <omp.h>

void contact_forces::accumulate(Ball_group& state, bool write_step,
                                int world_rank, int world_size)
{
    // Local aliases preserve the existing OpenMP array reductions and formulas.
    const auto& attrs = state.attrs;
    auto* group = state.group;
    auto* R = state.R;
    auto* pos = state.pos;
    auto* vel = state.vel;
    auto* m = state.m;
    auto* w = state.w;
    auto* moi = state.moi;
    auto* distances = state.distances;
    auto* acc = state.acc;
    auto* aacc = state.aacc;
    auto& PE = state.PE;

    const auto& linear = attrs.interactions.linear;
    const auto& vdw = attrs.interactions.vdw;
    double dt = attrs.dt;
    int num_parts = attrs.num_particles;
    int threads = attrs.OMPthreads;
    // bool write_step = attrs.write_step;


    long long A;
    long long B;
    long long pc;
    long long lllen = attrs.num_particles;
    double t0 = omp_get_wtime();

    //Turned off for testing. Turn back on if you see this
    #pragma omp declare reduction(vec3_sum : vec3 : omp_out += omp_in)
    #pragma omp parallel for num_threads(threads)\
            reduction(vec3_sum:acc[:num_parts],aacc[:num_parts]) reduction(+:PE) \
            shared(world_rank,world_size,vdw,write_step,lllen,R,pos,vel,m,w,\
                linear,moi,distances,dt,attrs,group)\
            default(none) private(A,B,pc)
    for (pc = world_rank + 1; pc <= (((lllen*lllen)-lllen)/2); pc += world_size)
    {
        long double pd = (long double)pc;
        pd = (sqrt(pd*8.0L+1.0L)+1.0L)*0.5L;
        pd -= 0.00001L;
        A = (long long)pd;
        B = (long long)((long double)pc-(long double)A*((long double)A-1.0L)*.5L-1.0L);

        if (attrs.weld && group[A] == group[B])
        {
            continue;
        }


        const double sumRaRb = R[A] + R[B];
        const vec3 rVecab = pos[B] - pos[A];  // Vector from a to b.
        const double dist = rVecab.norm();
        const double overlap = sumRaRb - dist;
        const int e = static_cast<unsigned>(A * (A - 1) * 0.5) + B;
        vec3 totalForceOnA{0, 0, 0};

        if (overlap > 0) {
            const double Ra = R[A];
            const double Rb = R[B];
            const double k = interactions::linear_hysteretic::step_stiffness(linear, dist, distances[e]);
            const auto contact = interactions::linear_hysteretic::evaluate(
                linear, k, rVecab, dist, overlap, Ra, Rb,
                vel[A], vel[B], w[A], w[B]);
            const double h = vdw.min_effective_separation;
            const vec3 attraction = interactions::vdw::step_force(vdw, Ra, Rb, h) * rVecab.normalized();
            totalForceOnA = contact.force_a + attraction;
            aacc[A] += contact.torque_a / moi[A];
            aacc[B] += contact.torque_b / moi[B];
            if (write_step) {
                PE += interactions::vdw::potential(vdw, Ra, Rb, h)
                      + interactions::linear_hysteretic::potential(k, overlap);
            }
        } else  // Non-contact forces:
        {

            // No collision: Include gravity and vdw:
            // const vec3 gravForceOnA = (G * m[A] * m[B] * grav_scale / (dist * dist)) * (rVecab / dist);
            const vec3 gravForceOnA = {0.0,0.0,0.0};
            // Cohesion (non-contact) h must be positive or h + Ra + Rb becomes catastrophic cancellation:
            double h = std::fabs(overlap);
            if (h < vdw.min_effective_separation)  // If h is closer to 0 (almost touching), use hmin.
            {
                h = vdw.min_effective_separation;
            }
            const double Ra = R[A];
            const double Rb = R[B];
            const vec3 vdwForceOnA = interactions::vdw::step_force(vdw, Ra, Rb, h) * rVecab.normalized();

            /////////////////////////////
            // totalForceOnA = {0.0,0.0,0.0};//vdwForceOnA + gravForceOnA;
            totalForceOnA = vdwForceOnA + gravForceOnA;
            // totalForceOnA = vdwForceOnA;
            // totalForceOnA = gravForceOnA;
            /////////////////////////////
            if (write_step) {
                // PE += -G * m[A] * m[B] * grav_scale / dist; // Gravitational

                const double U_vdw = interactions::vdw::potential(vdw, Ra, Rb, h);
                PE += U_vdw;  // Van Der Waals TURN ON FOR REAL SIM
            }

            // todo this is part of push_apart. Not great like this.
            // For pushing apart overlappers:
            // vel[A] = { 0,0,0 };
            // vel[B] = { 0,0,0 };
        }

        // Newton's equal and opposite forces applied to acceleration of each ball:
        acc[A] += totalForceOnA / m[A];
        acc[B] -= totalForceOnA / m[B];


        // So last distance can be known for COR:
        distances[e] = dist;

    }

}
#endif
