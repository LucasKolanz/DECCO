/**
 * @file rigid_body_state.cpp
 * @brief Store welded geometry and advance group motion.
 * @ingroup decco_rigid_body
 * @see @ref decco_rigid_guide
 */
// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "rigid_body_state.hpp"
#include "../utilities/matrix3.hpp"

void RigidBodyState::resize(std::size_t num_groups, std::size_t num_particles)
{
    wh.resize(num_groups);
    w.resize(num_groups);
    pos.resize(num_groups);
    velh.resize(num_groups);
    vel.resize(num_groups);
    q.resize(num_groups);
    aacc.resize(num_groups);
    acc.resize(num_groups);

    offset_body.resize(num_particles);
    mass.resize(num_groups);
    moi_body.resize(num_groups);
    moi_inv_body.resize(num_groups);
}

void RigidBodyState::release()
{
    std::vector<vec3>().swap(wh);
    std::vector<vec3>().swap(w);
    std::vector<vec3>().swap(pos);
    std::vector<vec3>().swap(velh);
    std::vector<vec3>().swap(vel);
    std::vector<rotation>().swap(q);
    std::vector<vec3>().swap(offset_body);
    std::vector<mat3>().swap(moi_body);
    std::vector<mat3>().swap(moi_inv_body);
    std::vector<double>().swap(mass);
    std::vector<vec3>().swap(aacc);
    std::vector<vec3>().swap(acc);
}

void RigidBodyState::half_step(double dt)
{
    for (std::size_t g = 0; g < pos.size(); ++g)
    {
        velh[g] = vel[g] + 0.5 * acc[g] * dt;
        wh[g] = w[g] + 0.5 * aacc[g] * dt;
        pos[g] +=  velh[g] * dt;

        aacc[g] = {0,0,0};
        acc[g] = {0,0,0};

        // The quaternion update multiplies a body-frame increment on the right.
        vec3 omega_local = q[g].worldToLocal(wh[g]);


        q[g].exponential_integrate(omega_local, dt);
    }
}

void RigidBodyState::full_step(double dt)
{
    for (std::size_t g = 0; g < pos.size(); g++)
    {
        // Velocity for next step:
        vel[g] = velh[g] + 0.5 * acc[g] * dt;
        w[g] = wh[g] + 0.5 * aacc[g] * dt;
    }
}

vec3 RigidBodyState::angular_momentum(std::size_t g) const
{
    vec3 omega_body = q[g].worldToLocal(w[g]);

    vec3 L_body = matrix3::multiply(moi_body[g], omega_body);

    return q[g].localToWorld(L_body);
}
