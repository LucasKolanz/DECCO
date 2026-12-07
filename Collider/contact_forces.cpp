// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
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

    double Ha = attrs.Ha;
    double u_r = attrs.u_r;
    double u_s = attrs.u_s;
    double kin = attrs.kin;
    double kout = attrs.kout;
    double h_min = attrs.h_min;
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
            shared(world_rank,world_size,Ha,write_step,lllen,R,pos,vel,m,w,\
                u_r,u_s,moi,kin,kout,distances,h_min,dt,attrs,group)\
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
        const vec3 rVecba = -rVecab;
        const double dist = (rVecab).norm();

        //////////////////////
        // const double grav_scale = 3.0e21;
        //////////////////////

        // Check for collision between Ball and otherBall:
        double overlap = sumRaRb - dist;



        vec3 totalForceOnA{0, 0, 0};

        // Distance array element: 1,0    2,0    2,1    3,0    3,1    3,2 ...
        int e = static_cast<unsigned>(A * (A - 1) * .5) + B;  // a^2-a is always even, so this works.
        double oldDist = distances[e];
        /////////////////////////////
        // double inoutT;
        /////////////////////////////
        // Check for collision between Ball and otherBall.
        if (overlap > 0)
        {



            double k;
            if (dist >= oldDist) {
                k = kout;
            } else {
                k = kin;
            }

            // Cohesion (in contact) h must always be h_min:
            // constexpr double h = h_min;
            const double h = h_min;
            const double Ra = R[A];
            const double Rb = R[B];
            const double h2 = h * h;
            // constexpr double h2 = h * h;
            const double twoRah = 2 * Ra * h;
            const double twoRbh = 2 * Rb * h;

            // Test new vdw force equation with less division
            const double d1 = h2 + twoRah + twoRbh;
            const double d2 = d1 + 4 * Ra * Rb;
            const double numer = 64*Ha*Ra*Ra*Ra*Rb*Rb*Rb*(h+Ra+Rb);
            const double denomrecip = 1/(6*d1*d1*d2*d2);
            const vec3 vdwForceOnA = (numer*denomrecip)*rVecab.normalized();

            // Elastic force:
            // vec3 elasticForceOnA{0, 0, 0};
            // if (std::fabs(overlap) > 1e-6)
            // {
            //     elasticForceOnA = -k * overlap * .5 * (rVecab / dist);
            // }
            const vec3 elasticForceOnA = -k * overlap * .5 * (rVecab / dist);
            ///////////////////////////////
            // elasticForce[A] += elasticForceOnA;
            // elasticForce[B] -= elasticForceOnA;
            ///////////////////////////////
            ///////////////////////////////
            ///////material parameters for silicate composite from Reissl 2023
            // const double Estar = 1e5*169; //in Pa
            // const double nu2 = 0.27*0.27; // nu squared (unitless)
            // const double prevoverlap = sumRaRb - oldDist;
            // const double rij = sqrt(std::pow(Ra,2)-std::pow((Ra-overlap/2),2));
            // const double Tvis = 15e-12; //Viscoelastic timescale (15ps)
            // // const double Tvis = 5e-12; //Viscoelastic timescale (5ps)
            // const vec3 viscoelaticforceOnA = -(2*Estar/nu2) *
            //                                  ((overlap - prevoverlap)/dt) *
            //                                  rij * Tvis * (rVecab / dist);
            const vec3 viscoelaticforceOnA = {0,0,0};
            ///////////////////////////////

            // Gravity force:
            // const vec3 gravForceOnA = (G * m[A] * m[B] * grav_scale / (dist * dist)) * (rVecab / dist); //SCALE MASS
            const vec3 gravForceOnA = {0,0,0};
            // const vec3 gravForceOnA = (G * m[A] * m[B] / (dist * dist)) * (rVecab / dist);

            // Sliding and Rolling Friction:
            vec3 slideForceOnA{0, 0, 0};
            vec3 rollForceA{0, 0, 0};
            vec3 torqueA{0, 0, 0};
            vec3 torqueB{0, 0, 0};

            // Shared terms:
            const double elastic_force_A_mag = elasticForceOnA.norm();
            const vec3 r_a = rVecab * R[A] / sumRaRb;  // Center to contact point
            const vec3 r_b = rVecba * R[B] / sumRaRb;
            const vec3 w_diff = w[A] - w[B];

            // Sliding friction terms:
            const vec3 d_vel = vel[B] - vel[A];
            const vec3 frame_A_vel_B = d_vel - d_vel.dot(rVecab) * (rVecab / (dist * dist)) -
                                       w[A].cross(r_a) - w[B].cross(r_a);

            // Compute sliding friction force:
            const double rel_vel_mag = frame_A_vel_B.norm();

            ////////////////////////////////////////// CALC THIS AT INITIALIZATION for all combos os Ra,Rb
            // const double u_scale = calc_VDW_force_mag(Ra,Rb,h_min_physical)/
            //                         vdwForceOnA.norm();         //Friction coefficient scale factor
            //////////////////////////////////////////
            if (rel_vel_mag > 1e-13)  // NORMAL ONE Divide by zero protection.
            {
                slideForceOnA = u_s * elastic_force_A_mag * (frame_A_vel_B / rel_vel_mag);
            }


            // Compute rolling friction force:
            const double w_diff_mag = w_diff.norm();
            // if (w_diff_mag > 1e-20)  // Divide by zero protection.
            // if (w_diff_mag > 1e-8)  // Divide by zero protection.
            if (w_diff_mag > 1e-13)  // NORMAL ONE Divide by zero protection.
            {
                rollForceA =
                    -u_r * elastic_force_A_mag * (w_diff).cross(r_a) /
                    (w_diff).cross(r_a).norm();
            }


            // Total forces on a:
            // totalForceOnA = {0.0,0.0,0.0};//viscoelaticforceOnA + gravForceOnA + elasticForceOnA + slideForceOnA + vdwForceOnA;
            totalForceOnA = viscoelaticforceOnA + gravForceOnA + elasticForceOnA + slideForceOnA + vdwForceOnA;



            // Total torque a and b:
            // torqueA = r_a.cross(slideForceOnA + rollForceA);
            // torqueB = r_b.cross(-slideForceOnA + rollForceA); // original code
            // Rolling resistance as an equal-and-opposite torque pair
            const vec3 rollTorqueA =
                (0.5 * (r_a - r_b)).cross(rollForceA);

            torqueA = r_a.cross(slideForceOnA) + rollTorqueA;
            torqueB = r_b.cross(-slideForceOnA) - rollTorqueA;

            aacc[A] += torqueA / moi[A];
            aacc[B] += torqueB / moi[B];

            if (write_step) {
                // No factor of 1/2. Includes both spheres:
                // PE += -G * m[A] * m[B] * grav_scale / dist + 0.5 * k * overlap * overlap;
                // PE += -G * m[A] * m[B] / dist + 0.5 * k * overlap * overlap;

                // Van Der Waals + elastic:
                const double diffRaRb = R[A] - R[B];
                const double z = sumRaRb + h;
                const double two_RaRb = 2 * R[A] * R[B];
                const double denom_sum = z * z - (sumRaRb * sumRaRb);
                const double denom_diff = z * z - (diffRaRb * diffRaRb);
                const double U_vdw =
                    -Ha / 6 *
                    (two_RaRb / denom_sum + two_RaRb / denom_diff +
                    log(denom_sum / denom_diff));
                PE += U_vdw + 0.5 * k * overlap * overlap; ///TURN ON FOR REAL SIM
            }
        } else  // Non-contact forces:
        {

            // No collision: Include gravity and vdw:
            // const vec3 gravForceOnA = (G * m[A] * m[B] * grav_scale / (dist * dist)) * (rVecab / dist);
            const vec3 gravForceOnA = {0.0,0.0,0.0};
            // Cohesion (non-contact) h must be positive or h + Ra + Rb becomes catastrophic cancellation:
            double h = std::fabs(overlap);
            if (h < h_min)  // If h is closer to 0 (almost touching), use hmin.
            {
                h = h_min;
            }
            const double Ra = R[A];
            const double Rb = R[B];
            const double h2 = h * h;
            const double twoRah = 2 * Ra * h;
            const double twoRbh = 2 * Rb * h;

            // const vec3 vdwForceOnA = Ha / 6 * 64 * Ra * Ra * Ra * Rb * Rb * Rb *
            //                              ((h + Ra + Rb) / ((h2 + twoRah + twoRbh) * (h2 + twoRah + twoRbh) *
            //                                                (h2 + twoRah + twoRbh + 4 * Ra * Rb) *
            //                                                (h2 + twoRah + twoRbh + 4 * Ra * Rb))) *
            //                              rVecab.normalized();
            // ==========================================
            // Test new vdw force equation with less division
            const double d1 = h2 + twoRah + twoRbh;
            const double d2 = d1 + 4 * Ra * Rb;
            const double numer = 64*Ha*Ra*Ra*Ra*Rb*Rb*Rb*(h+Ra+Rb);
            const double denomrecip = 1/(6*d1*d1*d2*d2);
            const vec3 vdwForceOnA = (numer*denomrecip)*rVecab.normalized();
            // ==========================================

            /////////////////////////////
            // totalForceOnA = {0.0,0.0,0.0};//vdwForceOnA + gravForceOnA;
            totalForceOnA = vdwForceOnA + gravForceOnA;
            // totalForceOnA = vdwForceOnA;
            // totalForceOnA = gravForceOnA;
            /////////////////////////////
            if (write_step) {
                // PE += -G * m[A] * m[B] * grav_scale / dist; // Gravitational

                const double diffRaRb = R[A] - R[B];
                const double z = sumRaRb + h;
                const double two_RaRb = 2 * R[A] * R[B];
                const double denom_sum = z * z - (sumRaRb * sumRaRb);
                const double denom_diff = z * z - (diffRaRb * diffRaRb);
                const double U_vdw =
                    -Ha / 6 *
                    (two_RaRb / denom_sum + two_RaRb / denom_diff + log(denom_sum / denom_diff));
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
