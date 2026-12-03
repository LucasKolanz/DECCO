// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "timestep_control.hpp"
#include "ball_group.hpp"
#include "../utilities/Utils.hpp"
#include <cmath>
#include <cstdlib>
#include <sstream>
#include <string>

void timestep_control::calibrate_dt(Ball_group& state, int Step, const double& customSpeed)
{
    const double dtOld = state.attrs.dt;

    std::string message = "";
    if (state.attrs.JKR)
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
        message += dToSci(state.attrs.v_collapse) + " = vCollapse | vMax = " + dToSci(state.attrs.v_max);
        if (state.attrs.v_max < state.attrs.v_collapse) { state.attrs.v_max = state.attrs.v_collapse; }

        // if (attrs.v_max < 1.0) { attrs.v_max = 1.0; }

        if (state.attrs.v_max < state.attrs.v_max_prev) {
            updateDTK(state, state.attrs.v_max);
            state.attrs.v_max_prev = state.attrs.v_max;
            message += "\nk: " + dToSci(state.attrs.kin) + "\tdt: " + dToSci(state.attrs.dt) + '\n';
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
    std::string initMessage;
    if (state.attrs.JKR)
    {
        initMessage = "Setting dt and k based on critical values for JKR sim.\n";
        double delta0 = state.a0[0]*state.a0[0]/(3.0*state.reducedR[0]);
        double deltac = pow(9.0/16.0,1.0/3.0)*delta0;
        double Fc = 3.0*pi*(state.reducedGamma[0])*state.reducedR[0];
        state.attrs.dt = 0.014*sqrt(state.m[0]*deltac/Fc);
    }
    else
    {
        initMessage = "Setting dt and k based on a velocity of "+dToSci(velocity)+" cm/s\n";
        state.attrs.kin = state.attrs.kConsts * state.attrs.r_max * velocity * velocity;
        state.attrs.kout = state.attrs.cor * state.attrs.kin;
        const double h2 = state.attrs.h_min * state.attrs.h_min;

        const double twoRminh = 2 * state.attrs.r_min * state.attrs.h_min;
        const double twoRmaxh = 2 * state.attrs.r_max * state.attrs.h_min;
        const double vdw_force_max = state.attrs.Ha / 6 * 64 * state.attrs.r_max * state.attrs.r_max * state.attrs.r_max * state.attrs.r_min * state.attrs.r_min * state.attrs.r_min *
                                     ((state.attrs.h_min + state.attrs.r_max + state.attrs.r_min) / ((h2 + twoRmaxh + twoRminh) * (h2 + twoRmaxh + twoRminh) *
                                                                 ((h2 + twoRmaxh + twoRminh) + 4 * state.attrs.r_max * state.attrs.r_min) *
                                                                 ((h2 + twoRmaxh + twoRminh) + 4 * state.attrs.r_max * state.attrs.r_min)));

        // // todo is it rmin*rmin or rmin*rmax
        const double elastic_force_max = state.attrs.kin * state.attrs.maxOverlap * state.attrs.r_min;
        const double regime = (vdw_force_max > elastic_force_max) ? vdw_force_max : elastic_force_max;
        const double regime_adjust = regime / (state.attrs.maxOverlap * state.attrs.r_min);

        state.attrs.dt = .01 * sqrt((state.attrs.fourThirdsPiRho / regime_adjust) * state.attrs.r_min * state.attrs.r_min * state.attrs.r_min); //NORMAL ONE
        // attrs.dt /= 2.0;

    }
    MPIsafe_print(std::cerr,initMessage);
    state.calc_helpfuls();



    std::stringstream message;
    message << "==================" << '\n';
    message << "dt set to: " << state.attrs.dt << '\n';
    if (!state.attrs.JKR)
    {
        message << "kin set to: " << state.attrs.kin << '\n';
        message << "kout set to: " << state.attrs.kout << '\n';
        message << "h_min set to: " << state.attrs.h_min << '\n';
        message << "Ha set to: " << state.attrs.Ha << '\n';
        message << "u_s set to: " << state.attrs.u_s << '\n';
        message << "u_r set to: " << state.attrs.u_r << '\n';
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
