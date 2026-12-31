/**
 * @file timestep_control.cpp
 * @brief Calibrate the physical step, spring coefficients and recording schedule.
 * @ingroup decco_integration
 * @see @ref decco_integration_guide
 */
// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "interactions/van_der_waals.hpp"
#include "timestep_control.hpp"
#include "interactions/interaction_validation.hpp"
#include "ball_group.hpp"
#include "../utilities/formatting.hpp"
#include <iostream>
#include <cmath>
#include <cstdlib>
#include <sstream>
#include <string>

void timestep_control::calibrate_dt(Ball_group& state, int Step, const double& customSpeed)
{
    if (state.attrs.interactions.models.dry_linear()) state.attrs.v_collapse = 0.0;
    const double dtOld = state.attrs.dt;

    std::string message = "";
    if (state.attrs.interactions.models.uses_wada())
    {
        updateDTK(state, -1.0); //JKR dt isn't set based on velocity.
    }
    else if (customSpeed > 0.0) {
        updateDTK(state, customSpeed);
        message += "CUSTOM SPEED: " + std::to_string(customSpeed) + '\n';
    } else {
        // std::cerr << vCollapse << " <- vCollapse | Lazz Calc -> " << M_PI * M_PI * G * pow(density, 4.
        // / 3.) * pow(mTotal, 2. / 3.) * rMax;

        state.attrs.v_max = state.getVelMax();

        message += '\n';

        // Take whichever velocity is greatest:
        message += formatting::scientific(state.attrs.v_collapse, 6) + " = vCollapse | vMax = " + formatting::scientific(state.attrs.v_max, 6);
        if (state.attrs.v_max < state.attrs.v_collapse) { state.attrs.v_max = state.attrs.v_collapse; }

        // A stationary dry group has no collapse speed to set the stiffness scale.
        if (state.attrs.interactions.models.dry_linear() && state.attrs.v_max == 0.0)
            state.attrs.v_max = 1.0; // cm/s for calibration only

        if (state.attrs.v_max < state.attrs.v_max_prev) {
            updateDTK(state, state.attrs.v_max);
            state.attrs.v_max_prev = state.attrs.v_max;
            message += "\nk: " + formatting::scientific(state.attrs.interactions.linear.loading_stiffness, 6) + "\tdt: " + formatting::scientific(state.attrs.dt, 6) + '\n';
        }
    }
    MPIsafe_print(std::cerr,message);

    message = "";

    if (Step == 0 or dtOld < 0) {
        state.attrs.steps = static_cast<unsigned long long>(state.attrs.simTimeSeconds / state.attrs.dt) + 1;
        if (state.attrs.steps < 0)
        {
            message += "ERROR: STEPS IS NEGATIVE.\n";
            message += "simTimeSeconds/dt = " + std::to_string(state.attrs.simTimeSeconds / state.attrs.dt)+'\n';
            message += "casted simTimeSeconds/dt (steps) = " + std::to_string(static_cast<int>(state.attrs.simTimeSeconds / state.attrs.dt))+'\n';
            message += "Exiting program now.\n";
            MPIsafe_print(std::cerr,message);
            exit(-1);
        }

        message += "Initial Steps: " + std::to_string(state.attrs.steps) + '\n';
    } else {
        // Round up only after scaling the full remaining count.
        state.attrs.steps = static_cast<unsigned long long>(std::ceil((dtOld / state.attrs.dt) * (state.attrs.steps - Step))) + Step;
        if (state.attrs.steps < 0)
        {
            message += "ERROR: STEPS IS NEGATIVE.\n";
            message += "dtOld/dt = " + std::to_string(dtOld / state.attrs.dt) + '\n';
            message += "(steps - Step) = " + std::to_string(state.attrs.steps - Step) + '\n';
            message += "Step = " + std::to_string(Step) + '\n';
            message += "Final steps = " + std::to_string(state.attrs.steps) + '\n';
            message += "Exiting program now.'\n'";
            MPIsafe_print(std::cerr,message);
            exit(-1);
        }
        message += "Steps: " + std::to_string(state.attrs.steps);
    }
    MPIsafe_print(std::cerr,message);

    message = "";

    if (state.attrs.timeResolution / state.attrs.dt > 1.) {
        state.attrs.skip = static_cast<unsigned long long>(floor(state.attrs.timeResolution / state.attrs.dt));
        message += "Skip: " + std::to_string(state.attrs.skip) + '\n';
    } else {
        message += "Desired time resolution is lower than dt. Setting to 1 second per skip.\n";
        state.attrs.skip = static_cast<unsigned long long>(floor(1. / state.attrs.dt));
    }
    MPIsafe_print(std::cerr,message);
}

void timestep_control::updateDTK(Ball_group& state, const double& velocity)
{
    auto& linear = state.attrs.interactions.linear;
    const auto& vdw = state.attrs.interactions.vdw;
    std::string initMessage;
    if (state.attrs.interactions.models.uses_wada())
    {
        interactions::validate_wada_timestep(state);
        initMessage = "Setting dt and k based on critical values for JKR sim.\n";
        double delta0 = state.wada.a0[0]*state.wada.a0[0]/(3.0*state.wada.reducedR[0]);
        double deltac = pow(9.0/16.0,1.0/3.0)*delta0;
        double Fc = 3.0*pi*(state.wada.reducedGamma[0])*state.wada.reducedR[0];
        state.attrs.dt = 0.014*sqrt(state.m[0]*deltac/Fc);
    }
    else
    {
        initMessage = "Setting dt and k based on a velocity of "+formatting::scientific(velocity, 6)+" cm/s\n";
        linear.loading_stiffness = linear.stiffness_prefactor * state.attrs.r_max * velocity * velocity;
        // Both branches use F = k * overlap / 2. Integrating to the same
        // peak overlap gives W_out / W_in = kout / kin = cor^2 for dry impact.
        const double restitution = linear.coefficient_of_restitution;
        linear.unloading_stiffness = restitution * restitution * linear.loading_stiffness;
        const bool dry = state.attrs.interactions.models.dry_linear();
        if (dry && (!std::isfinite(linear.loading_stiffness) || linear.loading_stiffness <= 0))
            throw std::invalid_argument("Dry contact requires finite positive loading stiffness");
        const double vdw_force_max = dry ? 0.0 : interactions::vdw::initial_force(
            vdw, state.attrs.r_max, state.attrs.r_min, vdw.min_effective_separation);

        // // todo is it rmin*rmin or rmin*rmax
        const double elastic_force_max = linear.loading_stiffness * linear.max_overlap_fraction * state.attrs.r_min;
        const double regime = (vdw_force_max > elastic_force_max) ? vdw_force_max : elastic_force_max;
        const double regime_adjust = regime / (linear.max_overlap_fraction * state.attrs.r_min);

        state.attrs.dt = .01 * sqrt((state.attrs.fourThirdsPiRho / regime_adjust) * state.attrs.r_min * state.attrs.r_min * state.attrs.r_min); //NORMAL ONE
        // attrs.dt /= 2.0;

    }
    MPIsafe_print(std::cerr,initMessage);
    state.calc_helpfuls();



    std::stringstream message;
    message << "==================" << '\n';
    message << "dt set to: " << state.attrs.dt << '\n';
    if (!state.attrs.interactions.models.uses_wada())
    {
        message << "kin set to: " << linear.loading_stiffness << '\n';
        message << "kout set to: " << linear.unloading_stiffness << '\n';
        if (!state.attrs.interactions.models.dry_linear()) {
            message << "h_min set to: " << vdw.min_effective_separation << '\n';
            message << "Ha set to: " << vdw.hamaker_constant << '\n';
        }
        message << "u_s set to: " << linear.sliding_friction << '\n';
        message << "u_r set to: " << linear.rolling_friction << '\n';
    }
    // if (vdw_force_max > elastic_force_max)
    // {
    //     message << "In the vdw regime.\n";
    // }
    // else
    // {
    //     message << "In the elastic regime.\n";
    // }
    // message << "==================" << std::endl;
    MPIsafe_print(std::cerr,message.str());
}

void timestep_control::calc_v_collapse(Ball_group& state)
{
    if (state.attrs.interactions.models.dry_linear()) {
        state.attrs.v_collapse = 0.0;
        return;
    }
    const auto& vdw = state.attrs.interactions.vdw;
    // Sim fall velocity onto cluster:
    // vCollapse shrinks if a ball escapes but velMax should take over at that point, unless it is
    // ignoring far balls.

    double twoRminh;
    double twoRmaxh;
    double vdwforce;
    double distance,distance2;
    double m_min = state.getMmin();
    double position = 0;
    double temp_dt = 0.1;
    int max_count = 10000;
    int count = 0;

    //The do while loop takes care of the case when 0.1 is way too big for dt
    //(particularly with vdw forces) and the inner loop overshoots too much
    do
    {
        position = 0;
        state.attrs.v_collapse = 0;

        // while (position < attrs.initial_radius) {
        while (position < state.attrs.initial_radius-vdw.min_effective_separation && count < max_count) {
            // todo - include vdw!!!

            //This is like the smallest ball falling into the largest ball due only to vdw force
            //starting at initial_radius to h_min
            distance = state.attrs.initial_radius-vdw.min_effective_separation-position;
            distance2 = distance*distance;
            twoRminh = 2 * state.attrs.r_min * distance;
            twoRmaxh = 2 * state.attrs.r_max * distance;
            vdwforce = vdw.hamaker_constant / 6 * 64 * state.attrs.r_max * state.attrs.r_max * state.attrs.r_max * state.attrs.r_min * state.attrs.r_min * state.attrs.r_min *
                                     ((vdw.min_effective_separation + state.attrs.r_max + state.attrs.r_min) / ((distance2 + twoRmaxh + twoRminh) * (distance2 + twoRmaxh + twoRminh) *
                                                                 ((distance2 + twoRmaxh + twoRminh) + 4 * state.attrs.r_max * state.attrs.r_min) *
                                                                 ((distance2 + twoRmaxh + twoRminh) + 4 * state.attrs.r_max * state.attrs.r_min)));
            state.attrs.v_collapse += vdwforce/m_min * temp_dt;


            //v_collapse due to gravity
            //Why is the radius always initial_radius and not initial_radius - position?
            // attrs.v_collapse += attrs.G * attrs.m_total / (attrs.initial_radius * attrs.initial_radius) * temp_dt;

            position += state.attrs.v_collapse * temp_dt;
            count++;
        }
        temp_dt /= 2;
    }while (position > (state.attrs.initial_radius-vdw.min_effective_separation)*2 && count < max_count);

    if (count >= max_count)
    {
        state.attrs.v_collapse = 1.0;
        MPIsafe_print(std::cerr,"WARNING: maximum iterations of calculating v_collapse hit, setting v_collapse to 1.0 cm/s.\n");
    }
    else
    {
        state.attrs.v_collapse = fabs(state.attrs.v_collapse);
    }
}

double timestep_control::getVelMax(Ball_group& state)
{
    state.attrs.v_max = 0;

    // todo - make this a manual set true or false to use soc so we know if it is being used or not.
    if (state.attrs.soc > 0) {
        for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) {
            if (state.vel[Ball].norm() > state.attrs.v_max)
            {
                state.attrs.v_max = state.vel[Ball].norm();
            }
        }

    } else {
        for (int Ball = 0; Ball < state.attrs.num_particles; Ball++) {

            if (state.vel[Ball].norm() > state.attrs.v_max)
            {
                state.attrs.v_max = state.vel[Ball].norm();
            }
        }

        // Is vMax for some reason unreasonably small? Don't proceed. Probably a finished sim.
        // This shouldn't apply to extremely destructive collisions because it is possible that no
        // particles are considered, so it will keep pausing.
        if (state.attrs.v_max < 1e-10) {
            MPIsafe_print(std::cerr,"\nWARNING: Max velocity in system is less than 1e-10.\n");
        }
    }

    return state.attrs.v_max;
}
