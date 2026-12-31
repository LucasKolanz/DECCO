/**
 * @file collision_setup.cpp
 * @brief Resolve the relative speed and prepare two aggregates for impact.
 * @ingroup decco_collision_setup
 */
// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "collision_setup.hpp"
#include "potential_energy.hpp"
#include "ball_group.hpp"
#include <iostream>
#include "../utilities/collision_geometry.hpp"
#include "../utilities/random_sampling.hpp"
#include "../utilities/random_engine.hpp"
#include "../utilities/formatting.hpp"
#include <cmath>
#include <cstdlib>
#include <string>

vec3 collision_setup::random_offset(Ball_group& projectile, Ball_group& target)
{

    const auto possible_radius = target.getRadius(target.getCOM()) + projectile.getRadius(projectile.getCOM());
    const auto projectile_vcom = projectile.getVCOM();
    // const auto projectile_radius = projectile.getRadius(projectile.getCOM());
    bool intersect = false;
    int count = 0;
    vec3 shift;
    vec3 new_position = vec3(0,0,0);
    const auto local_coords = geometry::local_coordinates(geometry::to_double3(projectile_vcom));
    do {
        const auto rand_y = random_engine::rand_between(-possible_radius, possible_radius);
        const auto rand_z = random_engine::rand_between(-possible_radius, possible_radius);
        count++;

        for (size_t i = 0; i < projectile.attrs.num_particles; ++i) {
            shift = geometry::perpendicular_shift(local_coords, rand_y, rand_z);
            auto test_pos = projectile.pos[i] - shift;
            for (size_t j = 0; j < target.attrs.num_particles; j++) {
                // Check that velocity intersects one of the spheres:
                if (geometry::line_sphere_intersect(test_pos, projectile_vcom, target.pos[j], target.R[j] + projectile.R[i])) {
                    // new_position = projectile.getCOM()+shift;
                    intersect = true;
                    break;
                }
            }
            if (intersect)
            {
                break;
            }
        }
    } while (!intersect);

    projectile.move(-shift);
    return shift;
}

double collision_setup::calc_group_noncontact_PE(const Ball_group_attributes& attrs, Ball_group& projectile, Ball_group& target)
{
    return potential_energy::calc_group_noncontact_PE(attrs, projectile, target);
}

double collision_setup::calc_eta_velocity(Ball_group_attributes& attrs, double eta, Ball_group& projectile, Ball_group& target)
{

    if (eta > 0 && attrs.interactions.models.attraction_model == AttractionModel::None)
        throw std::invalid_argument("Positive eta requires a long-range attraction model");
    const double proj_PE = projectile.calc_noncontact_PE();
    const double targ_PE = target.calc_noncontact_PE();
    const double PEsys = proj_PE + targ_PE + calc_group_noncontact_PE(attrs,projectile,target);
    const double mp = projectile.attrs.m_total;
    const double mt = target.attrs.m_total;

    const double vp = sqrt(2 * eta * fabs(PEsys) * (mp / (mt * (mp+mt))));

    attrs.v_custom = vp + vp*(mp/mt);

    return attrs.v_custom;

}

double collision_setup::calc_max_bolt_velocity(double temp, double mass)
{
    double a = std::sqrt(Kb*temp/mass);
    return random_sampling::max_bolt_dist(a);
}

void collision_setup::pos_and_vel_for_collision(const Ball_group_attributes& attrs, Ball_group& projectile, Ball_group& target)
{

    target.attrs.initial_radius = target.getRadius(target.getCOM());

    // Collision velocity calculation:
    // Make it so collision velocity is v_custom and
    // the velocity of the center of mass is zero
    const double mSmall = projectile.attrs.m_total;
    const double mBig = target.attrs.m_total;
    const double mTot = mBig + mSmall;
    // const double vSmall = -sqrt(2 * KEfactor * fabs(PEsys) * (mBig / (mSmall * mTot))); // Negative
    // because small offsets right.
    const double vBig = std::fabs(attrs.v_custom)*(mSmall)/(mTot);     //-(mSmall / mBig) * vSmall;  // Negative to oppose projectile.
    const double vSmall = std::fabs(vBig-attrs.v_custom);
    // const double vBig = 0; // Dymorphous override.

    if (std::isnan(vSmall) || std::isnan(vBig)) {
        MPIsafe_print(std::cerr,"A VELOCITY WAS NAN!!!!!!!!!!!!!!!!!!!!!!\n\n");
        MPIsafe_exit(EXIT_FAILURE);
    }

    vec3 projectile_direction;
    if (attrs.typeSim == BCCA || attrs.typeSim == BPCA || attrs.typeSim == BAPA)
    {
        projectile_direction = random_sampling::rand_unit_vec3();
        // projectile_direction = vec3(-1,0,0);
    }
    else
    {
        projectile_direction = vec3(-1,0,0);
    }

    MPIsafe_print(std::cerr,"Projectile direction: ("+formatting::scientific(projectile_direction, 6)+")\n");

    projectile.kick(vSmall*projectile_direction);
    target.kick(vBig*(-projectile_direction));


    if (attrs.impactParameter < 0.0)
    {
        //move the projectile so it is barely not touching the target
        projectile.move((projectile.attrs.initial_radius + target.attrs.initial_radius)*(-projectile_direction));

        //give the projectile a random offset such that they still collide
        const auto offset = random_offset(projectile, target);
        MPIsafe_print(std::cerr,"Applying random offset of "+formatting::scientific(offset, 6)+" cm.\n");

    }
    else
    {
        // TODO::MAke this work in any direction, not just xy plane
        // MPIsafe_print(std::cerr,"ERROR::if you made it here, you need to finish this code before this can run.");
        // MPIsafe_exit(-1);
        projectile.move((projectile.attrs.initial_radius + target.attrs.initial_radius)*(-projectile_direction));

        projectile.offset(
            projectile.attrs.initial_radius + projectile.getRmax(), target.attrs.initial_radius + target.getRmax(), attrs.impactParameter);
        MPIsafe_print(std::cerr,"Applying impact parameter of "+std::to_string(attrs.impactParameter)+".\n");
    }

    //Now we can move the aggregates apart a little bit if they are touching
    //If they are touching, move the projectile in projectile_direction
    collision_setup::moveApart(projectile_direction,projectile,target);

}

void collision_setup::overwrite_v_custom(Ball_group_attributes& attrs, Ball_group& projectile, Ball_group& target)
{

    if (attrs.eta > 0)
    {
        attrs.v_custom = calc_eta_velocity(attrs,attrs.eta,projectile,target);
        std::string message("v_custom set to "+std::to_string(attrs.v_custom)+ "cm/s based on an eta of "+
            std::to_string(attrs.eta)+".\n");
        MPIsafe_print(std::cerr,message);

        if (attrs.temp > 0)
        {
            message = "WARNING: Both attrs.eta and attrs.temp are greater than 0. Defaulting to setting attrs.v_custom based on eta (ignoring temperature).\n";
            MPIsafe_print(std::cerr,message);
        }
    }
    else if (attrs.temp > 0)
    {
        attrs.v_custom = calc_max_bolt_velocity(attrs.temp,projectile.getMass());
        std::string message("v_custom set to "+formatting::scientific(attrs.v_custom, 6)+ "cm/s based on a temp of "+
            formatting::scientific(attrs.temp, 6)+" degrees K and a mass of "+formatting::scientific(projectile.getMass(), 6)+" grams.\n");
        MPIsafe_print(std::cerr,message);
    }
    else if (attrs.v_custom < 0)
    {
        MPIsafe_print(std::cerr,"ERROR: eta, temp, and v_custom were not specified. One of these should be positive.\n");
    }
    else
    {
        MPIsafe_print(std::cerr,"v_custom has a value of "+std::to_string(attrs.v_custom)+"cm/s based on the value in the input file.\n");
    }
}

bool collision_setup::is_touching(Ball_group &projectile,Ball_group &target)
{
    for (int i = 0; i < projectile.attrs.num_particles; ++i)
    {
        for (int j = 0; j < target.attrs.num_particles; ++j)
        {
            if((projectile.R[i]+target.R[j]) > (projectile.pos[i] - target.pos[j]).norm())
            {
                return true;
            }
        }
    }
    return false;
}

void collision_setup::moveApart(const vec3 &projectile_direction,Ball_group &projectile,Ball_group &target)
{

    double min_r = projectile.attrs.r_min > target.attrs.r_min ? target.attrs.r_min : projectile.attrs.r_min;

    bool touching = collision_setup::is_touching(projectile,target);


    while (touching)
    {
        projectile.move(-min_r*projectile_direction);
        touching = collision_setup::is_touching(projectile,target);
    }
}
