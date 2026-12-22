// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "simulation_initialization.hpp"
#include "ball_group.hpp"
#include "simulation_io.hpp"
#include "../utilities/Utils.hpp"
#include "../utilities/formatting.hpp"
#include "../utilities/MPI_utilities.hpp"
#include <iostream>
#include <string>

void simulation_initialization::initialize_configured(Ball_group& state, const std::string& path, int index)
{



    if (state.attrs.typeSim == BPCA || state.attrs.typeSim == BCCA || state.attrs.typeSim == BAPA)
    {
        state.aggregationInit(path,index);
    }
    else if (state.attrs.typeSim == collider)
    {
        state.colliderInit(path);
        // MPIsafe_print(std::cerr,"COLLIDER NOT IMPLIMENTED. NOW EXITING . . .\n");
        // MPIsafe_exit(-1);
    }
    else if (state.attrs.typeSim == relax)
    {
        if (state.attrs.relax_index > 0)
        {
            state.relaxInit(path);
        }
        else
        {
            std::string message("ERROR: simType is relax but relax_index is ("+std::to_string(state.attrs.relax_index)+") < 0\n");
            MPIsafe_print(std::cerr,message);
        }
    }
    else if (state.attrs.typeSim == custom)
    {
        state.customInit();
    }
    else
    {
        std::string message("ERROR: simType is not set.\n");
        MPIsafe_print(std::cerr,message);
        MPIsafe_exit(-1);
    }



}

void simulation_initialization::relaxInit(Ball_group& state, const std::string path)
{
    int restart;
    restart = state.attrs.v2 ? 0 : state.check_restart(path,/*relax=*/true);
    bool relax;
    int index;
    std::string filename;

    if (restart == 1)
    {
        filename = find_restart_point(path,-1,/*relax=*/true);
        MPIsafe_print(std::cerr,"Restarting is not yet ready for relax jobs. Finish this section to use it.");
        MPIsafe_exit(0);
    }
    else if (restart == 0)
    {
        //relax should be false because in this case filename is what we want to load
        //so if this is not a restart, we want to load the final state of the non-relaxed version
        filename = simulation_io::find_stage(path,state.attrs.relax_index);
        if (filename.empty()) filename = find_file_name(path,state.attrs.relax_index,/*relax=*/false);
    }
    // If the simulation is complete exit now. Otherwise, the call to
    //find_restart_point will possibly delete one of the data files
    else if (restart == 2)
    {
        MPIsafe_print(std::cerr,"Simulation already complete. Now exiting. . .\n");
        MPIsafe_exit(0);
    }
    else
    {
        std::string message("ERROR: restart code '"+std::to_string(restart)+"' not recognized.\n");
        MPIsafe_print(std::cerr,message);
        MPIsafe_exit(-1);
    }

    state.loadSim(path, filename.substr(filename.find_last_of('/')+1,filename.size()));
    state.zeroVel();
    // zeroAngVel();

    state.calc_v_collapse();
    if (state.attrs.dt < 0)
    {
        if (state.attrs.v_custom < 1.0)
        {
            state.calibrate_dt(0, 1.0);
        } //This value of 0.36 seems to work well, but a better approximation would be beneficial
        else
        {
            state.calibrate_dt(0, state.attrs.v_custom);
        }
        // calibrate_dt(0, attrs.v_custom);
    }
    state.simInit_cond_and_center(false);

}

void simulation_initialization::colliderInit(Ball_group& state, const std::string path)
{
    // parse_input_file(std::string(path));
    state.sim_init_two_cluster(path, state.attrs.projectileName, state.attrs.targetName);
    state.calc_v_collapse(); //Move this into sim_init_two_clusters so it is run when aggregates are centered at origin. Use the larger of the two if different
    state.calibrate_dt(0, state.attrs.v_custom);
    state.simInit_cond_and_center(true);
    state.attrs.start_index = state.attrs.num_particles;
}

void simulation_initialization::aggregationInit(Ball_group& state, const std::string path,const int index/*=-1*/)
{
    int restart;
    const auto source = index >= 0 ? simulation_io::find_stage(path,index) : std::string{};
    if (index < 0 && state.attrs.v2) restart = 0;
    else if (index < 0)
    {
        restart = state.check_restart(path);
    }
    else
    {
        restart = 1;
    }

    // If the simulation is complete exit now. Otherwise, the call to
    //find_restart_point will possibly delete one of the data files
    if (restart == 2)
    {
        MPIsafe_print(std::cerr,"Simulation already complete. Now exiting. . .\n");
        MPIsafe_exit(0);
    }

    std::string filename;
    if (!source.empty() && simulation_io::is_v2(source)) filename = source;
    else if (restart) filename = find_restart_point(path,index);

    bool just_restart = false;

    if (filename == "")
    {
        just_restart = true;
    }


    if (!just_restart && restart==1)
    {
        MPIsafe_print(std::cerr,std::string("Loading sim "+filename+'\n'));
        state.loadSim(path, filename.substr(filename.find_last_of('/')+1,filename.size()));


        // loadSim(path, filename);
        state.calc_v_collapse();
        // getMass();
        if (state.attrs.dt < 0)
            state.calibrate_dt(0, state.attrs.v_custom);
        state.simInit_cond_and_center(false);
    }
    else if (restart == 0 || just_restart)
    {
        state.generate_ball_field(state.attrs.genBalls);
        state.placeBalls(state.attrs.genBalls);

        if (!state.attrs.weld)
        {
            state.setGroup(0);
        }

        state.attrs.m_total = state.getMass();
        state.calc_v_collapse();

        //We can't trust v_collapse to set the correct k and dt for now. So just set it to 1 here if it is less
        if (state.attrs.v_custom < 1.0)
        {
            state.attrs.v_custom = 1.0;
        }


        state.simInit_cond_and_center(true);
        state.calibrate_dt(0, state.attrs.v_custom);


    }
    else
    {
        std::string message("ERROR: restart code '"+std::to_string(restart)+"' not recognized.\n");
        MPIsafe_print(std::cerr,message);

        MPIsafe_exit(-1);
    }

}

void simulation_initialization::customInit(Ball_group& state)
{
    int nBalls = 3;
    state.attrs.num_particles = nBalls;
    state.attrs.num_groups = 2;
    state.allocate_group(nBalls);
    if (state.attrs.JKR)
    {
        state.allocate_group_JKR(nBalls);
        state.JKRpropertiesInit(state.attrs.material);
        // JKRreducedInit();
    }


    if (state.attrs.weld)
    {
        state.allocate_weld_group(state.attrs.num_groups);
        // setGroup(0);
        state.group[0] = 0;
        state.group[1] = 0;
        state.group[2] = 1;
        // group[3] = 1;
        for (int i = 0; i < state.attrs.num_particles; ++i)
        {
            std::cerr<<"particle, group: "<<i<<','<<state.group[i]<<std::endl;
        }
    }


    state.R[0] = 1e-5;
    state.R[1] = 1e-5;
    state.R[2] = 1e-5;
    // R[3] = 1e-5;
    // R[4] = 1e-5;

    state.m[0] = state.attrs.density*(4.0/3.0)*pi*state.R[0]*state.R[0]*state.R[0];
    state.m[1] = state.attrs.density*(4.0/3.0)*pi*state.R[1]*state.R[1]*state.R[1];
    state.m[2] = state.attrs.density*(4.0/3.0)*pi*state.R[2]*state.R[2]*state.R[2];
    // m[3] = attrs.density*(4.0/3.0)*pi*R[3]*R[3]*R[3];
    // m[4] = density[4]*(4.0/3.0)*pi*R[4]*R[4]*R[4];

    state.moi[0] = .4 * state.m[0] * state.R[0] * state.R[0];
    state.moi[1] = .4 * state.m[1] * state.R[1] * state.R[1];
    state.moi[2] = .4 * state.m[2] * state.R[2] * state.R[2];
    // moi[3] = .4 * m[3] * R[3] * R[3];
    // moi[4] = .4 * m[4] * R[4] * R[4];

    state.w[0] = {0,0,0};
    state.w[1] = {0,0,0};
    state.w[2] = {0.0, 0.0, 0.0};
    // w[3] = {0.0, 0.0, 0.0};
    // w[2] = {752265.8421657234, 376018.648718707, 835191.9320559916};
    // w[1] = {0.0, 0.0, 0.0};
    // w[0] = {0.0, 0.0, 0.0};
    // w[3] = {7554669.291625383, 2093452.4801920392, 1877168.3680082832};

    double offset =  1e-5;
    state.pos[0] = {-1.5e-5,0,0};
    state.pos[1] = {1.5e-5,0,0};
    state.pos[2] = {1.5e-5,4e-5,0};
    // pos[3] = {4.5e-5,4e-5,0};
    state.pos[0] += offset;
    state.pos[1] += offset;
    state.pos[2] += offset;
    // pos[3] += offset;

    for (int i = 0; i < state.attrs.num_particles; ++i)
    {
        std::cerr<<"particle pos: "<<state.pos[i]<<std::endl;
    }
    // pos[2] = {-4.183354924010277e-06, -1.968872614076021e-05, 1.6772367295500178e-05};
    // pos[3] = {6.731180869497584e-06, 9.769827737882628e-06, -2.291274687465032e-05};

    // pos[0] = {0, R[0] , 0};
    // // pos[1] = {0,-9.98938e-6, 0};
    // pos[1] = {0.1*R[2],-R[1], 0};
    // pos[2] = {0.1*R[2],-(R[1]+2*R[2]), 0};
    // // pos[3] = {-0.1*R[3],R[0]+2*R[3], 0};
    // pos[3] = {R[4]*30,R[0]+R[3], 0};
    // pos[2] = {0,-(R[1]+2*R[2]), 0};
    // pos[3] = {0,R[0]+2*R[3], 0};
    // pos[4] = {0,R[0]+4*R[3], 0};

    // double bel = 35.0;
    // double bel = 50.0;
    double bel = 1.75;
    // std::cout<<"velocity of impact: "<<bel*2<<std::endl;
    state.vel[0] = {bel,0,0};
    state.vel[1] = {bel,0,0};
    state.vel[2] = {0,-bel,0};
    // vel[3] = {0,-2*bel,0};

    // vel[0] = {0,0,0};
    // vel[1] = {0,0,0};
    // vel[2] = {0,0,0};
    // vel[3] = {0,0,0};

    if (state.attrs.JKR)
    {
        // allocate_group_JKR(nBalls);
        // JKRpropertiesInit(attrs.material);
        state.JKRreducedInit();
    }

    state.calc_helpfuls(true);
    state.attrs.m_total = state.getMass();
    state.calc_v_collapse();
    state.simInit_cond_and_center(false);
    // if (attrs.dt < 0)
    if (1)
    {
        // if (attrs.v_custom < 1.0)
        // {
        //     calibrate_dt(0, 1.0);
        // } //This value of 0.36 seems to work well, but a better approximation would be beneficial
        // else
        // {
        //     calibrate_dt(0, attrs.v_custom);
        // }
        state.calibrate_dt(0, bel);
    }
}

void simulation_initialization::simInit_cond_and_center(Ball_group& state, bool add_prefix)
{
    std::string message("==================\ndt: "
                        + formatting::scientific(state.attrs.dt, 6) + '\n'
                        + "k : " + formatting::scientific(state.attrs.kin, 6) + '\n'
                        + "Skip: " + std::to_string(state.attrs.skip) + '\n'
                        + "Steps: " + std::to_string(state.attrs.steps) + '\n'
                        + "==================\n");

    MPIsafe_print(std::cerr,message);


    if (state.attrs.num_particles > 1)
    {
        state.to_origin();
    }



    // Compute physics between all balls. Distances, collision forces, energy totals, total mass:
    if (state.attrs.JKR)
    {
        // JKRpropertiesInit(); //initalize elastic properties for all balls
        // JKRreducedInit(); //this is called in init_conditions which is called in all the Init functions below
        state.init_conditions_JKR();
    }
    else
    {
        state.init_conditions();
    }


    // Name the file based on info above:
    if (add_prefix)
    {
        state.attrs.output_prefix += "_k" + formatting::scientific(state.attrs.kin)
            + "_Ha" + formatting::scientific(state.attrs.Ha)
            + "_dt" + formatting::scientific(state.attrs.dt) + "_";
    }

}

void simulation_initialization::sim_init_two_cluster(Ball_group& state,
    const std::string& path,
    const std::string& projectileName,
    const std::string& targetName)
{
    // if (attrs.weld)
    // {
    //     MPIsafe_print(std::cerr,"ERROR: this function isn't compatable with WELD. Fix this to continue. . . now exiting.");
    //     MPIsafe_exit(0);
    // }
    // Load file data:
    std::string message("TWO CLUSTER SIM\nFile 1: " + projectileName + "\nFile 2: " + targetName + '\n');
    MPIsafe_print(std::cerr,message);


    std::string projectilePath = projectileName.substr(0,projectileName.find_last_of('/')+1);
    std::string targetPath = targetName.substr(0,targetName.find_last_of('/')+1);
    std::string pName = projectileName.substr(projectileName.find_last_of('/')+1,projectileName.length());
    std::string tName = targetName.substr(targetName.find_last_of('/')+1,targetName.length());

    Ball_group projectile;
    projectile.parse_input_file(projectilePath);
    if (state.attrs.v2) {
        projectile.attrs.v2 = true;
        projectile.attrs.JKR = state.attrs.JKR;
        projectile.attrs.material = state.attrs.material;
    }
    projectile.loadSim(projectilePath, pName);
    projectile.calc_v_collapse();
    projectile.to_origin();

    Ball_group target;
    target.parse_input_file(targetPath);
    if (state.attrs.v2) {
        target.attrs.v2 = true;
        target.attrs.JKR = state.attrs.JKR;
        target.attrs.material = state.attrs.material;
    }
    target.loadSim(targetPath, tName);
    target.calc_v_collapse();
    target.to_origin();

    if (state.attrs.weld)
    {
        //Order matters here since target is merged first
        //If order changes, set_num_groups wont work.
        target.setGroup(0);
        target.set_num_groups();
        projectile.setGroup(1);
        projectile.set_num_groups();
    }
    else
    {
        target.setGroup(0);
        projectile.setGroup(0);
    }


    state.attrs.num_particles = projectile.attrs.num_particles + target.attrs.num_particles;

    //Update v_custom if temp or eta are greater than zero
    state.overwrite_v_custom(projectile,target);

    MPIsafe_print(std::cerr,"Total number of particles in sim: "+std::to_string(state.attrs.num_particles) + '\n');

    // DO YOU WANT TO STOP EVERYTHING?
    projectile.zeroAngVel();
    projectile.zeroVel();
    target.zeroAngVel();
    target.zeroVel();

    const vec3 com = target.getCOM();
    const vec3 vcom = target.getVCOM();


    state.pos_and_vel_for_collision(projectile,target);
    // if (attrs.JKR){pos_and_vel_for_collision_JKR(projectile,target);}
    // else{pos_and_vel_for_collision(projectile,target);}

    // projectile.calc_momentum("Projectile");
    // target.calc_momentum("Target");

    state.allocate_group(projectile.attrs.num_particles + target.attrs.num_particles);
    if (state.attrs.v2 ? state.attrs.JKR : get_JKR(path))
    {
        state.allocate_group_JKR(projectile.attrs.num_particles + target.attrs.num_particles);
    }
    if (state.attrs.weld)
    {
        state.allocate_weld_group(projectile.attrs.num_groups + target.attrs.num_groups);
    }
    // double new_v_collapse = (projectile.attrs.v_collapse >= target.attrs.v_collapse) ? projectile.attrs.v_collapse : target.attrs.v_collapse;

    state.merge_ball_group(target);
    state.merge_ball_group(projectile);  // projectile second so smallest ball at end and largest ball at front
                                   // for dt/k calcs.

    if (state.attrs.weld)
    {
        state.set_num_groups();
    }

    if (state.attrs.v2 && state.attrs.JKR) {
        state.JKRpropertiesInit(state.attrs.material);
        state.JKRreducedInit();
    }
    // attrs.v_collapse = new_v_collapse;




    //move center of mass to origin
    state.to_origin();

    // attrs.output_prefix = projectileName + targetName + "T" + rounder(attrs.KEfactor, 4) + "_vBig" +
    //                 scientific(vBig) + "_vSmall" + scientific(vSmall) + "_IP" +
    //                 rounder(attrs.impactParameter * 180 / 3.14159, 2) + "_rho" + rounder(attrs.density, 4);
}
