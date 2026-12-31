/**
 * @file aggregate_growth.cpp
 * @brief Select a growth projectile and assemble the next candidate stage.
 * @ingroup decco_collision_setup
 */
// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "interactions/interaction_dispatch.hpp"
#include "interactions/interaction_initialization.hpp"
#include "aggregate_growth.hpp"
#include "initial_forces.hpp"
#include "interactions/interaction_validation.hpp"
#include <iostream>
#include "../utilities/random_sampling.hpp"
#include "../utilities/random_engine.hpp"
#include <cctype>
#include <stdexcept>
#include <chrono>
#include <cmath>
#include <fstream>
#include <thread>

namespace {
bool isAllDigits(const std::string& s) {
    if (s.empty()) return false;
    for (char c : s) {
        if (!std::isdigit(static_cast<unsigned char>(c))) {
            return false;
        }
    }
    return true;
}

// Retain the filesystem iteration order used by seeded single-level jobs.
std::vector<std::string> numeric_suffixes(const std::string& path)
{
    const fs::path base(path);
    const auto directory = base.has_parent_path() ? base.parent_path() : fs::path(".");
    const auto prefix = path.empty() || path.back() == '/' ? std::string{} : base.filename().string();
    std::vector<std::string> matches;
    if (!fs::is_directory(directory)) return matches;
    for (const auto& entry : fs::directory_iterator(directory)) {
        if (!fs::is_directory(entry)) continue;
        const auto name = entry.path().filename().string();
        if (name.compare(0, prefix.size(), prefix) != 0) continue;
        const auto suffix = name.substr(prefix.size());
        if (isAllDigits(suffix)) matches.push_back(suffix);
    }
    return matches;
}
} // namespace

std::string aggregate_growth::get_rand_projectile_folder(const std::string& folder)
{
    constexpr int max_tries = 10000;
    for (int attempt = 0; attempt < max_tries; ++attempt) {
        std::string result;
        for (std::size_t i = 0; i < folder.size(); ++i) {
            if (folder[i] != '{') {
                result += folder[i];
                continue;
            }

            const auto close = folder.find('}', i + 1);
            if (close == std::string::npos)
                throw std::invalid_argument("Unclosed projectile placeholder in " + folder);

            const auto suffixes = numeric_suffixes(result);
            if (suffixes.empty()) {
                if (i == folder.find('{'))
                    throw std::runtime_error("No matching projectile directories for " + result);
                result.clear();
                break;
            }
            result += suffixes[random_engine::rand_int_between(0, static_cast<int>(suffixes.size()) - 1)];
            i = close;
        }
        if (!result.empty() && fs::exists(result)) return result;
        if (folder.find('{') == std::string::npos) break;
    }
    throw std::runtime_error("No existing projectile path for " + folder);
}

void aggregate_growth::wait_for_projectile(const std::string projectile_folder, const int index, const double max_wait_time)
{

    std::string file_base = projectile_folder+std::to_string(index);

    //check that file exists, if not wait until it exists or max wait time reached
    std::ifstream f;
    int time_slept = 0;
    int interval = 10; //seconds
    while (time_slept<=max_wait_time)
    {
        f.open(file_base+"_checkpoint.txt");
        if (f.good())
        {
            f.close();
            break;
        }
        f.close();
        std::this_thread::sleep_for(std::chrono::seconds(interval));
        time_slept += interval;
        MPIsafe_print(std::cerr,"Waited "+std::to_string(interval)+" seconds for the projectile to checkpoint.\n");
    }

    if (time_slept>=max_wait_time)
    {
        MPIsafe_print(std::cerr,"ERROR: verify_projectile waited the max time of "+std::to_string(max_wait_time)+" seconds for projectile to checkpoint but it didn't :(. Now exiting.");
        MPIsafe_exit(-1);
    }

    MPIsafe_print(std::cerr,"Waited a total of "+std::to_string(time_slept)+" second(s) for the projectile to checkpoint.\n");
}

Ball_group aggregate_growth::make_bpca_projectile(Ball_group& target)
{
    // Random particle to origin
    std::string location = "";

    Ball_group projectile(1, target.attrs.interactions.models);
    projectile.parse_input_file(target.attrs.output_folder);
    projectile.attrs.interactions.models = target.attrs.interactions.models;
    projectile.attrs.interactions.wada = target.attrs.interactions.wada;
    interactions::initialize_generated(projectile);
    projectile.setGroup(0);

    projectile.w[0] = {0, 0, 0};
    projectile.moi[0] = target.calc_moi(projectile.R[0], projectile.m[0]);

    // projectile.sphereInit();
    projectile.calc_helpfuls(true);


    // Velocity toward origin:
    //Update v_custom if temp or eta are greater than zero
    target.overwrite_v_custom(projectile);

    target.pos_and_vel_for_collision(projectile);

    return projectile;
}

Ball_group aggregate_growth::make_bcca_projectile(Ball_group& target, const bool symmetric)
{
    // if symmetric, ball group should just be a copy
    // otherwise, get an aggregate from a differnt folder

    Ball_group projectile;


    if (symmetric)
    {
        // projectile = target;
        projectile = Ball_group(target);

    }
    else
    {
        // strip off the "{index}_" at the end of the file name because this constructor
        // doesnt need it
        // rand_projectile_folder = data->getFileName().substr(0,data->getFileName().length()-1-std::to_string(target.attrs.num_particles).length());

        std::string rand_projectile_folder = get_rand_projectile_folder(target.attrs.random_folder_template);

        MPIsafe_print(std::cerr,"Getting random projectile from: "+rand_projectile_folder+'\n');

        target.verify_projectile(rand_projectile_folder,target.attrs.num_particles,86400);

        // exit(0);
        // projectile = Ball_group(rand_projectile_file);
        projectile = Ball_group(rand_projectile_folder,target.attrs.num_particles);
    }

    projectile.to_origin();

    //find velocity of projectile
    // Velocity toward origin:
    //Update v_custom if temp or eta are greater than zero
    target.overwrite_v_custom(projectile);

    target.pos_and_vel_for_collision(projectile);

    if (target.attrs.weld)
    {
        projectile.setGroup(target.attrs.num_groups);
    }
    else
    {
        projectile.setGroup(0);
    }


    return projectile;
}

void aggregate_growth::validate_bapa_size(const Ball_group_attributes& attrs)
{
    if (attrs.M == 1)
        throw std::invalid_argument("BAPA with M=1 is monomer growth. Use simType=BPCA instead.");
}

Ball_group aggregate_growth::make_bapa_projectile(Ball_group& target)
{
    validate_bapa_size(target.attrs);

    int projectile_size = target.attrs.M;

    //We want to randomly choose an M
    if (target.attrs.M < 0)
    {
        double max_bound = target.attrs.M_max*1.0;
        double min_bound = target.attrs.M_min*1.0;
        projectile_size = -1;
        //Get a lognormally distributed whole number
        double dist_size = -1.0;
        int test_int;
        //for loop so we don't accidently get infinite loop
        for (int i = 0; i < 10000; ++i)
        {
            dist_size = random_sampling::lognorm_dist(2.0,0.75);
            if (!std::isfinite(dist_size)) continue;
            if (dist_size < min_bound || dist_size > max_bound) continue;

            test_int = static_cast<int>(std::round(dist_size));
            if (test_int < target.attrs.M_min || test_int > target.attrs.M_max) continue;

            projectile_size = test_int;
            break;
        }
        if (projectile_size < 0)
        {
            MPIsafe_print(std::cerr,"ERROR: Max iterations hit in BAPA_projectile_init.\n");
            MPIsafe_exit(-1);
        }
    }

    Ball_group projectile;
    if (projectile_size >= 3)
    {
        std::string rand_projectile_folder = get_rand_projectile_folder(target.attrs.random_folder_template);
        MPIsafe_print(std::cerr,"Getting projectile of index "+std::to_string(projectile_size)+" from: "+rand_projectile_folder+'\n');
        projectile = Ball_group(rand_projectile_folder,projectile_size);
    }
    else if (projectile_size == 2)
    {
        projectile = Ball_group(projectile_size, target.attrs.interactions.models);
        projectile.parse_input_file(target.attrs.output_folder);
        projectile.generate_ball_field(projectile_size);
        projectile.placeBalls(projectile_size);
    }
    else if (projectile_size == 1)
    {
        // A mixed-size draw can be a monomer. BPCA already resolves speed and placement.
        projectile = target.BPCA_projectile_init();
        if (target.attrs.weld) projectile.setGroup(target.attrs.num_groups);
        return projectile;
    }
    else
    {
        MPIsafe_print(std::cerr,"ERROR: projectile size in BAPA_projectile_init is '"+std::to_string(projectile_size)+"' <= 0\n");
        MPIsafe_exit(-1);
    }

    if (target.attrs.weld)
    {
        // int new_group = set_num_groups();
        projectile.setGroup(target.attrs.num_groups);
        // projectile.allocate_weld_group(1);
        // projectile.init_weld_vectors();

        // projectile.setGroup(new_group+1);
    }

    target.overwrite_v_custom(projectile);

    target.pos_and_vel_for_collision(projectile);


    return projectile;
}

Ball_group aggregate_growth::append_projectile(Ball_group& target, const simType simtype)
{
    return interactions::dispatch(target.attrs.interactions.models, [&](auto physics) {
        return append_projectile(physics, target, simtype);
    });
}

template<class Physics>
Ball_group aggregate_growth::append_projectile(Physics, Ball_group& target, const simType simtype)
{
    // Reject invalid requests before centering or kicking a caller-owned target.
    if (simtype == BAPA) validate_bapa_size(target.attrs);
    MPIsafe_print(std::cerr,"Add Projectile\n");

    target.to_origin();

    Ball_group projectile;

    if (simtype == BPCA)
    {
        projectile = target.BPCA_projectile_init();
    }
    else if (simtype == BCCA)
    {
        projectile = target.BCCA_projectile_init(target.attrs.symmetric);
    }
    else if (simtype == BAPA)//Ballistic Aggregate as Particle Aggregation
    {
        projectile = target.BAPA_projectile_init();
    }


    // projectile.calc_momentum("Projectile");
    // calc_momentum("Target");
    Ball_group new_group{projectile.attrs.num_particles + target.attrs.num_particles, target.attrs.interactions.models};

    int new_num_particles = projectile.attrs.num_particles + target.attrs.num_particles;
    int new_num_groups = projectile.attrs.num_groups + target.attrs.num_groups;

    if (target.attrs.weld)
    {
        new_group.attrs.weld = target.attrs.weld;
        new_group.allocate_weld_group(new_num_groups);
    }

    // new_group.attrs = target.attrs;
    // new_group.attrs.num_groups = new_num_groups;

    new_group.merge_ball_group(target);
    new_group.merge_ball_group(projectile);

    // Preserve combined dimensions while inheriting the target settings.
    const int new_num_pairs = new_group.attrs.num_pairs;
    new_group.attrs = target.attrs;
    new_group.attrs.num_pairs = new_num_pairs;
    new_group.attrs.num_particles_added = new_num_particles;
    new_group.attrs.num_groups = new_num_groups;
    new_group.attrs.num_particles = new_num_particles;
    interactions::initialize_existing(new_group);

    // Hack - if v_custom is less than 1 there are problems if dt is calibrated to this
    //        if v_custom is greater than 1 you need to calibrate dt to that v_custom
    if (target.attrs.v_custom < 1)
    {
        new_group.calibrate_dt(0, 1);
    }
    else
    {
        new_group.calibrate_dt(0, target.attrs.v_custom);
    }

    if constexpr (Physics::contact == ContactModel::Wada) {
        initial_forces::init_conditions_JKR(new_group);
    } else {
        interactions::validate_execution(new_group.attrs.interactions.models, new_group.attrs.weld);
        interactions::validate_storage(new_group);
        initial_forces::init_conditions<Physics::attraction>(new_group);
    }
    new_group.to_origin();

    return new_group;
}

template Ball_group aggregate_growth::append_projectile(interactions::LinearVdw, Ball_group&, simType);
template Ball_group aggregate_growth::append_projectile(interactions::LinearNone, Ball_group&, simType);
template Ball_group aggregate_growth::append_projectile(interactions::Wada, Ball_group&, simType);
