/**
 * @file rigid_body_dynamics.cpp
 * @brief Convert particle motion and contact loads to rigid-body state.
 * @ingroup decco_rigid_body
 * @see @ref decco_rigid_guide
 */
// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "rigid_body_dynamics.hpp"
#include "ball_group.hpp"
#include "../utilities/matrix3.hpp"
#include "../utilities/rotation.hpp"
#include "../utilities/formatting.hpp"
#include <algorithm>
#include <cstdlib>
#include <iostream>

void rigid_body_dynamics::set_group_masses(Ball_group& state)
{
    //set current masses to zero
    std::fill(state.rigid.mass.begin(),state.rigid.mass.end(),0.0);

    //fill masses
    for (int ball = 0; ball < state.attrs.num_particles; ++ball)
    {
        state.rigid.mass[state.group[ball]] += state.m[ball];
    }

    //check that group_masses are not zero (or negative for some reason)
    for (int g = 0; g < state.attrs.num_groups; ++g)
    {
        if (state.rigid.mass[g] <= 1e-50)
        {
            MPIsafe_print(std::cerr,"ERROR: group mass is "+formatting::scientific(state.rigid.mass[g], 6)+" g. exiting to avoid divide by zero. Now exiting. . .\n");
            MPIsafe_exit(-1);
        }
    }
}

void rigid_body_dynamics::init_weld_vectors(Ball_group& state)
{
    for (int g = 0; g < state.attrs.num_groups; ++g)
    {
        state.rigid.acc[g] = {0.0,0.0,0.0};
        state.rigid.aacc[g] = {0.0,0.0,0.0};
        state.rigid.q[g] = {1,{0,0,0}};
    }
    state.calc_offsets_coms();//This needs to be after rigid.q is initialized

    state.set_group_masses();

    for (int g = 0; g < state.attrs.num_groups; ++g)
    {
        state.rigid.moi_body[g] = state.calc_group_moi_local(g);
        state.rigid.moi_inv_body[g] = matrix3::inverse(state.rigid.moi_body[g]);
    }

    state.group_vel_from_monomer();
    state.group_w_from_monomer();//This must come after the group velocities are set

}

void rigid_body_dynamics::calc_offsets_coms(Ball_group& state)
{
    for (int g = 0; g < state.attrs.num_groups; ++g)
    {
        state.rigid.pos[g] = state.calc_group_com(g);
        for (int Ball = 0; Ball < state.attrs.num_particles; ++Ball)
        {
            if (g == state.group[Ball])
            {
                vec3 rho_world = state.pos[Ball] - state.rigid.pos[g];
                state.rigid.offset_body[Ball] = state.rigid.q[g].worldToLocal(rho_world);
            }
        }
    }
}

void rigid_body_dynamics::group_vel_from_monomer(Ball_group& state)
{
    for (int g = 0; g < state.attrs.num_groups; ++g)
    {
        vec3 vcom = {0,0,0};
        double M = 0.0;

        for (int Ball = 0; Ball < state.attrs.num_particles; ++Ball)
        {
            if (state.group[Ball] == g)
            {
                vcom += state.m[Ball] * state.vel[Ball];
                M += state.m[Ball];
            }
        }

        state.rigid.vel[g] = vcom / M;
    }
}

void rigid_body_dynamics::group_w_from_monomer(Ball_group& state)
{

    for (int g = 0; g < state.attrs.num_groups; ++g)
    {
        vec3 L = {0,0,0};

        // Make sure this is the world-frame inertia tensor of group g
        // about the group COM.
        mat3 moi_group = state.calc_group_moi_world(g,state.rigid.pos[g]);
        // mat3 moi = calc_group_moi_local(g);

        for (int Ball = 0; Ball < state.attrs.num_particles; ++Ball)
        {

            if (state.group[Ball] == g)
            {
                // Body-frame stored offset -> world-frame offset
                vec3 rho = state.rigid.q[g].localToWorld(state.rigid.offset_body[Ball]);

                vec3 rho_expected = state.pos[Ball] - state.rigid.pos[g];

                // Velocity relative to group translation
                vec3 vrel = state.vel[Ball] - state.rigid.vel[g];

                // Angular momentum from translational motion about COM
                L += rho.cross(state.m[Ball] * vrel) + state.w[Ball]*state.moi[Ball];
            }
        }

        state.rigid.w[g] = matrix3::multiply(matrix3::inverse(moi_group),L);

    }
}

void rigid_body_dynamics::group_accs_from_monomer(Ball_group& state, int step, bool use_half_step)
{
    for (int currgroup = 0; currgroup < state.attrs.num_groups; ++currgroup)
    {
        vec3 group_force_world = {0,0,0};
        vec3 group_torque_world = {0,0,0};
        // double g_mass = 0;

        // std::cerr<<"g mass "<<currgroup<<": "<<rigid.mass[currgroup]<<std::endl;

        vec3 rho_world = {0,0,0};

        for (int Ball = 0; Ball < state.attrs.num_particles; ++Ball)
        {
            if (currgroup == state.group[Ball])
            {
                rho_world = state.rigid.q[currgroup].localToWorld(state.rigid.offset_body[Ball]);
                group_force_world += state.acc[Ball]*state.m[Ball];
                // Restore force and intrinsic torque from the two particle accelerations.
                group_torque_world += rho_world.cross(state.acc[Ball]*state.m[Ball]) + state.aacc[Ball]*state.moi[Ball];
            }
        }


        state.rigid.acc[currgroup] = group_force_world/state.rigid.mass[currgroup];

        const mat3 inertia_body = state.rigid.moi_body[currgroup];
        const mat3 moi_inverse = state.rigid.moi_inv_body[currgroup];

        const vec3 torque_local =
            state.rigid.q[currgroup].worldToLocal(group_torque_world);

        // Calculate angular acceleration for a given world-frame angular velocity
        auto calc_alpha = [&](const vec3& omega_world) -> vec3
        {
            const vec3 omega_local =
                state.rigid.q[currgroup].worldToLocal(omega_world);

            const vec3 Iw = matrix3::multiply(inertia_body, omega_local);

            const vec3 total_torque =
                torque_local - omega_local.cross(Iw);

            const vec3 alpha_local =
                matrix3::multiply(moi_inverse, total_torque);

            return state.rigid.q[currgroup].localToWorld(alpha_local);
        };

        if (use_half_step)
        {
            // Predict acceleration using half-step angular velocity
            const vec3 alpha_pred = calc_alpha(state.rigid.wh[currgroup]);

            // Predict end-of-step angular velocity
            const vec3 omega_pred =
                state.rigid.wh[currgroup] + 0.5 * state.attrs.dt * alpha_pred;

            // Reuse the same pose and torque. Only the gyroscopic term changes.
            state.rigid.aacc[currgroup] = calc_alpha(omega_pred);
        }
        else
        {
            // Initialization: use actual initial angular velocity
            state.rigid.aacc[currgroup] = calc_alpha(state.rigid.w[currgroup]);
        }


        if (state.rigid.acc[currgroup][0] != state.rigid.acc[currgroup][0] || state.rigid.aacc[currgroup][0] != state.rigid.aacc[currgroup][0])
        {
            std::cerr<<"step: "<<step<<std::endl;
            std::cerr<<"rigid.acc[currgroup]: "<<state.rigid.acc[currgroup]<<std::endl;
            std::cerr<<"rigid.aacc[currgroup]: "<<state.rigid.aacc[currgroup]<<std::endl;
            std::cerr<<"rigid.mass[currgroup]: "<<state.rigid.mass[currgroup]<<std::endl;
            std::cerr<<"rigid.w[currgroup]: "<<state.rigid.w[currgroup]<<std::endl;
            std::cerr<<"group_force_world: "<<group_force_world<<std::endl;
            exit(0);
        }

    }

}
