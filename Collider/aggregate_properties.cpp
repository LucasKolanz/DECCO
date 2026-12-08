// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "aggregate_properties.hpp"
#include "ball_group.hpp"
#include <cstdlib>
#include <iostream>
#include <unordered_set>

vec3 aggregate_properties::calc_group_com(const Ball_group& state, const int group_num)
{
    vec3 com = {0,0,0};
    double tot_mass = 0;
    for (int Ball = 0; Ball < state.attrs.num_particles; ++Ball)
    {
        if (state.group[Ball] == group_num)
        {
            tot_mass += state.m[Ball];
            com += state.m[Ball]*state.pos[Ball];
        }
    }
    com /= tot_mass;
    return com;
}

double aggregate_properties::calc_group_mass(const Ball_group& state, const int group_num)
{
    double tot_mass = 0;
    for (int Ball = 0; Ball < state.attrs.num_particles; ++Ball)
    {
        if (state.group[Ball] == group_num)
        {
            tot_mass += state.m[Ball];
        }
    }
    return tot_mass;
}

vec3 aggregate_properties::calc_momentum(const Ball_group& state, const std::string& of)
{
    vec3 pTotal = {0, 0, 0};
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) { pTotal += state.m[Ball] * state.vel[Ball]; }
    // fprintf(stderr, "%s Momentum Check: %.2e, %.2e, %.2e\n", of.c_str(), pTotal.x, pTotal.y, pTotal.z);
    return pTotal;
}

double aggregate_properties::getRadius(const Ball_group& state, const vec3& center)
{
    double radius = 0;
    if (state.attrs.num_particles > 1) {
        for (size_t i = 0; i < state.attrs.num_particles; i++) {
            const auto this_radius = (state.pos[i] - center).norm();
            if (this_radius > radius) radius = this_radius;
        }
    } else {
        radius = state.R[0];
    }

    return radius;
}

vec3 aggregate_properties::getCOM(const Ball_group& state)
{
    if (state.attrs.m_total > 0) {
        vec3 comNumerator;
        for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) { comNumerator += state.m[Ball] * state.pos[Ball]; }
        vec3 com = comNumerator / state.attrs.m_total;
        return com;
    } else {
        std::cerr << "Mass of cluster is zero in getCOM().\n";
        exit(EXIT_FAILURE);
    }
}

vec3 aggregate_properties::getVCOM(const Ball_group& state)
{
    if (state.attrs.m_total > 0) {
        vec3 vcomNumerator;
        for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) { vcomNumerator += state.m[Ball] * state.vel[Ball]; }
        vec3 vcom = vcomNumerator / state.attrs.m_total;
        return vcom;
    } else {
        std::cerr << "Mass of cluster is zero in getVCOM().\n";
        exit(EXIT_FAILURE);
    }
}

mat3 aggregate_properties::calc_group_moi_world(const Ball_group& state, const int& group_num, const vec3& group_com)
{
    mat3 moi = {{
        vec3{0,0,0},
        vec3{0,0,0},
        vec3{0,0,0}}};

    for (int Ball = 0; Ball < state.attrs.num_particles; ++Ball)
    {
        if (state.group[Ball] != group_num) continue;

        const double mass = state.m[Ball];

        // Position of monomer center relative to group COM
        const double x = state.pos[Ball][0] - group_com[0];
        const double y = state.pos[Ball][1] - group_com[1];
        const double z = state.pos[Ball][2] - group_com[2];

        // Point-mass contribution from monomer center offset from group COM
        moi[0][0] += mass * (y*y + z*z);
        moi[1][1] += mass * (x*x + z*z);
        moi[2][2] += mass * (x*x + y*y);

        moi[0][1] += -mass * x * y;
        moi[0][2] += -mass * x * z;
        moi[1][2] += -mass * y * z;

        // Self-inertia of spherical monomer about its own center
        // For a solid sphere: I = (2/5) m r^2
        const double Iself = (2.0/5.0) * mass * state.R[Ball] * state.R[Ball];

        moi[0][0] += Iself;
        moi[1][1] += Iself;
        moi[2][2] += Iself;
    }

    // Fill symmetric entries
    moi[1][0] = moi[0][1];
    moi[2][0] = moi[0][2];
    moi[2][1] = moi[1][2];

    return moi;
}

mat3 aggregate_properties::calc_group_moi_local(const Ball_group& state, const int& group_num)
{
    mat3 moi = {{
        vec3{0,0,0},
        vec3{0,0,0},
        vec3{0,0,0}}};

    for (int Ball = 0; Ball < state.attrs.num_particles; ++Ball)
    {
        if (state.group[Ball] != group_num) continue;

        const double mass = state.m[Ball];

        // Position of monomer center relative to group COM
        const double x = state.rigid.offset_body[Ball][0];
        const double y = state.rigid.offset_body[Ball][1];
        const double z = state.rigid.offset_body[Ball][2];

        // Point-mass contribution from monomer center offset from group COM
        moi[0][0] += mass * (y*y + z*z);
        moi[1][1] += mass * (x*x + z*z);
        moi[2][2] += mass * (x*x + y*y);

        moi[0][1] += -mass * x * y;
        moi[0][2] += -mass * x * z;
        moi[1][2] += -mass * y * z;

        // Self-inertia of spherical monomer about its own center
        // For a solid sphere: I = (2/5) m r^2
        const double Iself = (2.0/5.0) * mass * state.R[Ball] * state.R[Ball];

        moi[0][0] += Iself;
        moi[1][1] += Iself;
        moi[2][2] += Iself;
    }

    // Fill symmetric entries
    moi[1][0] = moi[0][1];
    moi[2][0] = moi[0][2];
    moi[2][1] = moi[1][2];

    return moi;
}

double aggregate_properties::getMass(Ball_group& state)
{
    state.attrs.m_total = 0;
    {
        for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) { state.attrs.m_total += state.m[Ball]; }
    }
    return state.attrs.m_total;
}

double aggregate_properties::getRmin(Ball_group& state)
{
    state.attrs.r_min = state.R[0];
    for (int Ball = 1; Ball < state.attrs.num_particles; Ball++) {
        if (state.R[Ball] < state.attrs.r_min) { state.attrs.r_min = state.R[Ball]; }
    }
    return state.attrs.r_min;
}

double aggregate_properties::getRmax(Ball_group& state)
{
    state.attrs.r_max = state.R[0];
    for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) {
        if (state.R[Ball] > state.attrs.r_max) { state.attrs.r_max = state.R[Ball]; }
    }
    return state.attrs.r_max;
}

double aggregate_properties::getMmin(const Ball_group& state)
{
    double m_min = state.m[0];
    for (int Ball = 1; Ball < state.attrs.num_particles; Ball++) {
        if (state.m[Ball] < m_min) { m_min = state.m[Ball]; }
    }
    return m_min;
}

double aggregate_properties::getMmax(const Ball_group& state)
{
    double m_max = state.m[0];
    for (int Ball = 1; Ball < state.attrs.num_particles; Ball++) {
        if (state.m[Ball] > m_max) { m_max = state.m[Ball]; }
    }
    return m_max;
}

int aggregate_properties::set_num_groups(Ball_group& state)
{
    state.attrs.num_groups = state.count_num_groups();
    return state.attrs.num_groups;
}

int aggregate_properties::count_num_groups(const Ball_group& state)
{
    std::unordered_set<int> unique_groups;

    for (int b = 0; b < state.attrs.num_particles; ++b)
    {
        unique_groups.insert(state.group[b]);
    }

    return unique_groups.size();
}

void aggregate_properties::calc_helpfuls(Ball_group& state, const bool includeRadius)
{
    state.attrs.r_min = state.getRmin();
    state.attrs.r_max = state.getRmax();
    state.attrs.m_total = state.getMass();

    state.attrs.v_max = state.getVelMax();

    if (includeRadius) {state.attrs.initial_radius = state.getRadius(state.getCOM());}
    state.attrs.soc = 4 * state.attrs.r_max + state.attrs.initial_radius;

    // soc = -1;

}
