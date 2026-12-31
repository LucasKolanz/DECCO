/**
 * @file motion_integration.cpp
 * @brief Predict particle positions and complete velocities for the linear CPU path.
 * @ingroup decco_integration
 * @see @ref decco_integration_guide
 */
// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "motion_integration.hpp"
#include "ball_group.hpp"
#include "../utilities/rotation.hpp"

void motion_integration::half_step_updates(Ball_group& state)
{
    if (!state.attrs.weld)
    {
        for (int Ball = 0; Ball < state.attrs.num_particles; Ball++)
        {
            // Update velocity half step:
            state.velh[Ball] = state.vel[Ball] + .5 * state.acc[Ball] * state.attrs.dt;

            // Update angular velocity half step:
            state.wh[Ball] = state.w[Ball] + .5 * state.aacc[Ball] * state.attrs.dt;

            // Update position:
            state.pos[Ball] += state.velh[Ball] * state.attrs.dt;

            // Reinitialize acceleration to be recalculated:
            state.acc[Ball] = {0, 0, 0};

            // Reinitialize angular acceleration to be recalculated:
            state.aacc[Ball] = {0, 0, 0};
        }
    }
    else
    {

        state.rigid.half_step(state.attrs.dt);

        for (int Ball = 0; Ball < state.attrs.num_particles; Ball++)
        {

            // pos[Ball] = rigid.pos[group[Ball]] + rho;
            vec3 rho = state.rigid.q[state.group[Ball]].localToWorld(state.rigid.offset_body[Ball]);


            state.pos[Ball]  = state.rigid.pos[state.group[Ball]] + rho;
            state.velh[Ball] = state.rigid.velh[state.group[Ball]] + state.rigid.wh[state.group[Ball]].cross(rho);
            state.wh[Ball] = state.rigid.wh[state.group[Ball]];

            // Reinitialize acceleration to be recalculated:
            state.acc[Ball] = {0, 0, 0};
            // Reinitialize angular acceleration to be recalculated:
            state.aacc[Ball] = {0, 0, 0};
        }
    }
}

void motion_integration::advance_velocities(Ball_group& state)
{

    if (!state.attrs.weld)
    {
        for (int Ball = 0; Ball < state.attrs.num_particles; Ball++)
        {
            // Velocity for next step:
            state.vel[Ball] = state.velh[Ball] + 0.5 * state.acc[Ball] * state.attrs.dt;
            state.w[Ball] = state.wh[Ball] + 0.5 * state.aacc[Ball] * state.attrs.dt;

        }
    }
    else
    {
        state.rigid.full_step(state.attrs.dt);

        for (int Ball = 0; Ball < state.attrs.num_particles; Ball++)
        {
            // Velocity for next step:
            vec3 rho = state.rigid.q[state.group[Ball]].localToWorld(state.rigid.offset_body[Ball]);
            state.vel[Ball] = state.rigid.vel[state.group[Ball]] + state.rigid.w[state.group[Ball]].cross(rho);
            state.w[Ball] = state.rigid.w[state.group[Ball]];
        }
    }
}
