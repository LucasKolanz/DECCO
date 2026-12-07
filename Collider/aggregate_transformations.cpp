// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "aggregate_transformations.hpp"
#include "ball_group.hpp"
#include "../utilities/MPI_utilities.hpp"
#include <iostream>
#include <string>

void aggregate_transformations::wspin(const Ball_group& state, const int g, const vec3& angvel)
{
    const vec3 com = state.getCOM();

    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++)
    {
        if (state.group[Ball] == g)
        {
            const vec3 r = state.pos[Ball] - com;
            state.vel[Ball] += angvel.cross(r);

            state.w[Ball] += angvel;
        }
    }
}

void aggregate_transformations::spin(const Ball_group& state, const vec3& angvel)
{
    const vec3 com = state.getCOM();

    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++)
    {
        const vec3 r = state.pos[Ball] - com;
        state.vel[Ball] += angvel.cross(r);

        state.w[Ball] += angvel;
    }
}

void aggregate_transformations::kick(const Ball_group& state, const vec3& vec)
{
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) { state.vel[Ball] += vec; }
}

void aggregate_transformations::move(const Ball_group& state, const vec3& vec)
{
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) { state.pos[Ball] += vec; }
}

void aggregate_transformations::zeroVel(const Ball_group& state)
{
    std::string message = "Zeroing linear velocity of Ball_group.\n";
    MPIsafe_print(std::cerr,message);
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) { state.vel[Ball] = {0, 0, 0}; }
}

void aggregate_transformations::zeroAngVel(const Ball_group& state)
{
    std::string message = "Zeroing angular velocity of Ball_group.\n";
    MPIsafe_print(std::cerr,message);
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) { state.w[Ball] = {0, 0, 0}; }
}

void aggregate_transformations::to_origin(const Ball_group& state)
{
    const vec3 com = state.getCOM();

    state.move(-com);
    // for (int Ball = 0; Ball < attrs.num_particles; Ball++) { pos[Ball] -= com; }
}

void aggregate_transformations::rotAll(const Ball_group& state, const char axis, const double angle)
{
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++)
    {
        state.pos[Ball] = state.pos[Ball].rot(axis, angle);
        state.vel[Ball] = state.vel[Ball].rot(axis, angle);
        state.w[Ball] = state.w[Ball].rot(axis, angle);
    }
}
