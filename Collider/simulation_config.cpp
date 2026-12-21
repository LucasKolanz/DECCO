// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "simulation_config.hpp"
#include "ball_group.hpp"
#include "../utilities/Utils.hpp"
#include <algorithm>
#include <cmath>
#include <sstream>

void simulation_config::parse_input_file(Ball_group_attributes& attrs, std::string location)
{
    MPIsafe_print(std::cerr,std::string("Parsing input file: "+location+"input.json\n"));
    json inputs = getJsonFromFolder(location);
    set_attribute(inputs,"output_folder",attrs.output_folder);
    if (attrs.output_folder == "")
    {
        MPIsafe_print(std::cerr,"ERROR: output_folder not specified in input.json. This cannot be left blank.");
        MPIsafe_exit(-1);
    }

    set_attribute(inputs,"data_directory",attrs.data_directory);
    set_attribute(inputs,"random_folder_template",attrs.random_folder_template);
    std::string temp_sim_type = "";
    set_attribute(inputs,"simType",temp_sim_type);
    std::string temp_symmetric = "";
    set_attribute(inputs,"symmetric",temp_symmetric);
    if (temp_sim_type == "BPCA")
    {
        attrs.typeSim = BPCA;
    }
    else if (temp_sim_type == "BCCA")
    {
        attrs.typeSim = BCCA;
        if (temp_symmetric == "True" || temp_symmetric == "true" || temp_symmetric == "1")
        {
            attrs.symmetric = true;
        }
        else if (temp_symmetric == "False" || temp_symmetric == "false" || temp_symmetric == "0")
        {
            attrs.symmetric = false;
        }
        else
        {
            MPIsafe_print(std::cerr,"Simulation input 'symmetric' must be either true or false. Setting to 'true' as default.");
            attrs.symmetric = true;
        }
    }
    else if (temp_sim_type == "BAPA")
    {
        attrs.typeSim = BAPA;
    }
    else if (temp_sim_type == "collider")
    {
        attrs.typeSim = collider;
    }
    else if (temp_sim_type == "relax")
    {
        attrs.typeSim = relax;
        set_attribute(inputs,"relaxIndex",attrs.relax_index);
        // attrs.relax_index = inputs["relaxIndex"];
    }
    else if (temp_sim_type == "custom")
    {
        attrs.typeSim = custom;
    }

    attrs.JKR = get_JKR(location);
    if (attrs.JKR)
    {
        std::string temp_material = "";
        set_attribute(inputs,"material",temp_material);
        if (temp_material == "amorphousCarbon")
        {
            attrs.material = amorphousCarbon;
        }
        else if (temp_material == "quartz")
        {
            attrs.material = quartz;
        }
        else
        {
            MPIsafe_print(std::cerr,"attribute 'material' with value '"+temp_material+"' is not valid.\n");
            MPIsafe_exit(-1);
        }
    }

    std::string temp_weld = "";
    set_attribute(inputs,"weld", temp_weld);
    if (temp_weld == "True" || temp_weld == "true" || temp_weld == "1")
    {
        attrs.weld = true;
    }
    else if (temp_weld == "False" || temp_weld == "false" || temp_weld == "0")
    {
        attrs.weld = false;
    }


    const auto schema = inputs.value("dataSchema", std::string("legacy"));
    if (schema != "legacy" && schema != "v2") {
        MPIsafe_print(std::cerr,"Expected legacy or v2 for dataSchema.\n");
        MPIsafe_exit(EXIT_FAILURE);
    }
    attrs.v2 = schema == "v2";
    std::string temp_dataFormat = "";
    set_attribute(inputs,"dataFormat",temp_dataFormat);
    if (temp_dataFormat == "h5" || temp_dataFormat == "hdf5")
    {
        attrs.data_type = 0;
        attrs.filetype = "h5";
    }
    else if (temp_dataFormat == "csv")
    {
        attrs.data_type = 1;
        attrs.filetype = "csv";
    }
    else if (attrs.v2) {
        MPIsafe_print(std::cerr,"Expected csv, h5 or hdf5 for dataFormat.\n");
        MPIsafe_exit(EXIT_FAILURE);
    }




    std::string temporary_distribution = "";
    set_attribute(inputs,"radiiDistribution",temporary_distribution);
    std::transform(temporary_distribution.begin(), temporary_distribution.end(), temporary_distribution.begin(), ::tolower);
    if (temporary_distribution == "lognormal" || temporary_distribution == "lognorm")
    {
        attrs.radiiDistribution = logNorm;
    }
    else if (temporary_distribution == "const" || temporary_distribution == "constant")
    {
        attrs.radiiDistribution = constant;
    }
    else
    {
        MPIsafe_print(std::cerr, "WARNING: radiiDistribution not specified. Defaulting to 'constant'.\n");
        attrs.radiiDistribution = constant;
    }

    set_attribute(inputs,"N",attrs.N);
    set_attribute(inputs,"M",attrs.M);
    if (attrs.M < 0)
    {
        std::string temp_m_range;
        set_attribute(inputs,"M_range",temp_m_range);
        if (temp_m_range != "")
        {
            char colon;
            std::stringstream ss(temp_m_range);
            ss >> attrs.M_min >> colon >> attrs.M_max;

            if (!(ss && colon == ':'))
            {
                MPIsafe_print(std::cerr, "ERROR: Format error in M_range. Should be two integers separated by a colon.\n");
                MPIsafe_exit(-1);
            }
        }
        // else
        // {
        //     MPIsafe_print(std::cerr,"ERROR: attribute M < 0 but M_range not specified in input file.\n");
        //     MPIsafe_exit(-1);
        // }
    }


    set_attribute(inputs,"dynamicTime",attrs.dynamicTime);
    set_attribute(inputs,"G",attrs.G);
    set_attribute(inputs,"density",attrs.density);
    set_attribute(inputs,"u_s",attrs.u_s);
    set_attribute(inputs,"u_r",attrs.u_r);
    set_attribute(inputs,"sigma",attrs.sigma);
    set_attribute(inputs,"Y",attrs.Y);
    set_attribute(inputs,"cor",attrs.cor);
    set_attribute(inputs,"simTimeSeconds",attrs.simTimeSeconds);
    set_attribute(inputs,"timeResolution",attrs.timeResolution);
    attrs.fourThirdsPiRho = 4. / 3. * pi * attrs.density;
    set_attribute(inputs,"scaleBalls",attrs.scaleBalls);
    set_attribute(inputs,"maxOverlap",attrs.maxOverlap);
    set_attribute(inputs,"KEfactor",attrs.KEfactor);

    set_attribute(inputs,"MPInodes",attrs.MAXMPInodes);
    attrs.MPInodes = attrs.MAXMPInodes;
    set_attribute(inputs,"OMPthreads",attrs.MAXOMPthreads);
    attrs.MAXOMPthreads = inputs["OMPthreads"];
    attrs.OMPthreads = attrs.MAXOMPthreads;

    //Specifying one of these will modify the velocity of the collision
    //If both are specified, then print out a warning and use eta.
    //However, v_custom can't be set until you know the mass of the projectile
    //if you are setting based on temp, so we do this in the init functions.
    set_attribute(inputs,"temp",attrs.temp);
    set_attribute(inputs,"eta",attrs.eta);

    std::string temp_v_custom = "";
    set_attribute(inputs,"v_custom",temp_v_custom);
    if (temp_v_custom == std::string("default") || temp_v_custom == "")
    {
        attrs.v_custom = -1;
    }
    else
    {
        attrs.v_custom = std::stod(temp_v_custom);
    }

    double temp_kConst = -1.0;
    set_attribute(inputs,"kConsts",temp_kConst);
    attrs.kConsts = temp_kConst * (attrs.fourThirdsPiRho / (attrs.maxOverlap * attrs.maxOverlap));
    set_attribute(inputs,"impactParameter",attrs.impactParameter);
    set_attribute(inputs,"Ha",attrs.Ha);
    double temp_h_min = -1.0;
    set_attribute(inputs,"h_min",temp_h_min);
    attrs.h_min = temp_h_min * attrs.scaleBalls;

    std::string temp_cone = "default";
    set_attribute(inputs,"cone",temp_cone);
    if (temp_cone == std::string("default"))
    {
        attrs.cone = pi/2;
    }
    else
    {
        attrs.cone = std::stod(temp_cone);
    }

    set_attribute(inputs,"properties",attrs.properties);
    set_attribute(inputs,"genBalls",attrs.genBalls);
    set_attribute(inputs,"attempts",attrs.attempts);
    set_attribute(inputs,"skip",attrs.skip);
    set_attribute(inputs,"steps",attrs.steps);
    set_attribute(inputs,"dt",attrs.dt);
    set_attribute(inputs,"kin",attrs.kin);
    set_attribute(inputs,"kout",attrs.kout);

    std::string temp_spaceRange = "default";
    set_attribute(inputs,"spaceRange",temp_spaceRange);
    if (temp_spaceRange == std::string("default"))
    {
        attrs.spaceRange = 4 * std::pow(
                        (1. / .74 * attrs.scaleBalls * attrs.scaleBalls * attrs.scaleBalls * attrs.genBalls),
                        1. / 3.);
    }
    else
    {
        attrs.spaceRange = std::stod(temp_spaceRange);
    }

    std::string temp_spaceRangeIncrement = "default";
    set_attribute(inputs,"spaceRangeIncrement",temp_spaceRangeIncrement);
    if (temp_spaceRangeIncrement == std::string("default"))
    {
        attrs.spaceRangeIncrement = attrs.scaleBalls * 3;
    }
    else
    {
        attrs.spaceRangeIncrement = std::stod(temp_spaceRangeIncrement);
    }

    set_attribute(inputs,"z0Rot",attrs.z0Rot);
    set_attribute(inputs,"y0Rot",attrs.y0Rot);
    set_attribute(inputs,"z1Rot",attrs.z1Rot);
    set_attribute(inputs,"y1Rot",attrs.y1Rot);

    set_attribute(inputs,"simTimeElapsed",attrs.simTimeElapsed);
    set_attribute(inputs,"projectileName",attrs.projectileName);
    set_attribute(inputs,"targetName",attrs.targetName);

    std::string temp_output_prefix = "default";
    set_attribute(inputs,"output_prefix",temp_output_prefix);
    if (temp_output_prefix == std::string("default"))
    {
        attrs.output_prefix = "";
    }

    set_attribute(inputs,"radiiFraction",attrs.radiiFraction);
    attrs.output_width = attrs.num_particles;

}

bool simulation_config::get_JKR(const std::string folder)
{
    json inputs = getJsonFromFolder(folder);
    bool JKR = false;
    std::string temp_JKR = "";
    set_attribute(inputs,"JKR", temp_JKR);
    if (temp_JKR == "True" || temp_JKR == "true" || temp_JKR == "1")
    {
        JKR = true;
    }
    else if (temp_JKR == "False" || temp_JKR == "false" || temp_JKR == "0")
    {
        JKR = false;
    }
    return JKR;
}
