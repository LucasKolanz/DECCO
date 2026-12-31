// Regression coverage for the public Ball_group configuration and IO interface.
#include "../Collider/ball_group.hpp"
#include "../Collider/aggregate_growth.hpp"
#include "../Collider/simulation_workflow.hpp"
#include "../utilities/random_engine.hpp"
#include "../utilities/random_sampling.hpp"
#include "../utilities/json_io.hpp"
#include "../Collider/simulation_config.hpp"
#include <stdexcept>
#include <cassert>
#include <fstream>
#include <iostream>

using nlohmann::json;

namespace {
void check_job_files(const std::string& folder)
{
    std::ofstream(folder + "input.json") << R"({"seed":101})";
    const auto log = folder + "seedFile.txt";
    std::ofstream(log) << "42\n";
    random_engine::seed_generators(101);
    const auto expected = random_engine::serialize_rng_state();
    random_engine::seed_generators(999);
    assert(simulation_workflow::set_seed_from_input(folder, log) == 101);
    assert(random_engine::serialize_rng_state() == expected);
    std::ifstream seeds(log);
    int first, second;
    assert(seeds >> first >> second);
    assert(first == 42 && second == 101);
    assert(!(seeds >> first));

    using aggregate_growth::get_rand_projectile_folder;
    fs::create_directories(folder + "job12/N_3");
    fs::create_directory(folder + "job12other");
    std::ofstream(folder + "job13") << "ignore regular files";
    assert(get_rand_projectile_folder(folder) == folder);
    assert(random_engine::serialize_rng_state() == expected);
    random_engine::rand_int_between(0, 0);
    const auto after_one = random_engine::serialize_rng_state();
    random_engine::restore_rng_state(expected);
    assert(get_rand_projectile_folder(folder + "job{id}/") == folder + "job12/");
    assert(random_engine::serialize_rng_state() == after_one);
    assert(get_rand_projectile_folder(folder + "job{id}/N_{n}/") == folder + "job12/N_3/");
    try {
        get_rand_projectile_folder(folder + "missing{id}");
        assert(false);
    } catch (const std::runtime_error&) {}
    try {
        get_rand_projectile_folder(folder + "job{id");
        assert(false);
    } catch (const std::invalid_argument&) {}
}
} // namespace

int main(int argc, char** argv)
{
    std::cout << "==============STARTING CONFIGURATION AND IO TESTS=============="<<std::endl;
    assert(argc == 3);
    const std::string folder = std::string(argv[1]) + "/";
    json input;
    std::ifstream(argv[2]) >> input;
    const auto defaults = input;
    input["output_folder"] = folder;
    input["dataFormat"] = "csv";
    input["simType"] = "BCCA";
    input["symmetric"] = "false";
    input["radiiDistribution"] = "lognormal";
    input["M_range"] = "3:15";
    input["v_custom"] = "2.5";
    input["weld"] = "true";
    input["steps"] = 20;
    input["skip"] = 2;
    input["dt"] = 0.001;
    auto parse_job = [&](const json& options) {
        std::ofstream(folder + "input.json") << options;
        Ball_group job;
        simulation_config::parse_input_file(job.attrs, folder, true);
        return job;
    };
    auto rejected = [&](const json& options) {
        try { parse_job(options); }
        catch (const std::invalid_argument&) { return true; }
        return false;
    };
    // One-monomer jobs use BPCA. Historical metadata remains readable as a source.
    for (const auto schema : {"legacy", "v2"}) {
        json growth = {{"simType", "BAPA"}, {"output_folder", folder}, {"N", 8},
                       {"dataSchema", schema}, {"dataFormat", "csv"}, {"M", 1}};
        try {
            parse_job(growth);
            assert(false);
        } catch (const std::invalid_argument& error) {
            assert(std::string(error.what()).find("BPCA") != std::string::npos);
        }
        Ball_group source;
        source.parse_input_file(folder);
        assert(source.attrs.M == 1 && source.attrs.typeSim == BAPA);
        growth["M"] = 2;
        assert(parse_job(growth).attrs.M == 2);
        growth["M"] = 1;
        growth["simType"] = "BPCA";
        assert(parse_job(growth).attrs.typeSim == BPCA);
    }
    Ball_group target(1, interactions::linear_vdw);
    target.attrs.typeSim = BAPA;
    target.attrs.M = 1;
    target.pos[0] = {3, 0, 0};
    target.attrs.m_total = target.m[0];
    for (bool append : {false, true}) {
        try {
            if (append) aggregate_growth::append_projectile(target, BAPA);
            else aggregate_growth::make_bapa_projectile(target);
            assert(false);
        } catch (const std::invalid_argument& error) {
            assert(std::string(error.what()).find("BPCA") != std::string::npos);
        }
        assert(target.pos[0].x == 3);
    }

    // Replay the accepted size draw, then compare the mixed path with a single BPCA placement.
    auto mixed = parse_job({{"simType", "BAPA"}, {"output_folder", folder}, {"N", 8},
                            {"M", -1}, {"M_range", "1:2"}, {"genBalls", 2},
                            {"v_custom", "5"}, {"temp", -1}, {"eta", -1},
                            {"impactParameter", 0}, {"radiiDistribution", "constant"}});
    mixed.generate_ball_field(2);
    mixed.setGroup(0);
    mixed.to_origin();
    Ball_group reference(mixed);
    random_engine::seed_generators(101);
    std::string before;
    for (int i = 0; i < 10000; ++i) {
        before = random_engine::serialize_rng_state();
        const double draw = random_sampling::lognorm_dist(2.0, 0.75);
        if (draw >= 1 && draw < 1.5) break;
        before.clear();
    }
    assert(!before.empty());
    auto expected = aggregate_growth::make_bpca_projectile(reference);
    const auto after = random_engine::serialize_rng_state();
    random_engine::restore_rng_state(before);
    auto actual = aggregate_growth::make_bapa_projectile(mixed);
    assert(actual.attrs.num_particles == 1);
    assert(random_engine::serialize_rng_state() == after);
    assert((actual.pos[0] - expected.pos[0]).norm() == 0);
    assert((actual.vel[0] - expected.vel[0]).norm() == 0);
    assert((mixed.vel[0] - reference.vel[0]).norm() == 0);

    // Exercise actual job parsing with a sparse historical input.
    json sparse = {{"simType", "collider"}, {"output_folder", folder},
                   {"dataSchema", "v2"}, {"dataFormat", "csv"},
                   {"_test", "ignored"}, {"scaleBalls", 2e-5}, {"density", 3.0}};
    auto inherited = parse_job(sparse);
    const auto& a = inherited.attrs;
    assert(a.v2 && !a.interactions.models.uses_wada() && a.data_type == 1);
    assert(a.OMPthreads == defaults.at("OMPthreads"));
    assert(a.output_buffer_frames == defaults.at("outputBufferFrames"));
    assert(a.lnSigma == defaults.at("lnSigma"));
    assert(a.maxConnectedFails == defaults.at("maxConnectedFails"));
    assert(a.interactions.vdw.min_effective_separation == defaults.at("h_min").get<double>() * 2e-5);
    assert(a.fourThirdsPiRho == (4. / 3.) * pi * 3.0);
    const auto resolved = simulation_config::resolved_input(folder, true);
    assert(!resolved.contains("_comment") && !resolved.contains("_test"));
    assert(resolved.at("seed") == defaults.at("seed"));
    assert(json_io::read_input(folder) == sparse);
    assert(!get_interaction_models(folder).uses_wada());

    assert(a.interactions.models.contact_model == ContactModel::LinearHysteretic);
    assert(a.interactions.models.attraction_model == AttractionModel::VanDerWaals);
    assert(!defaults.contains("JKR"));
    for (const auto& key : {"contactModel", "attractionModel"}) {
        auto bad = sparse;
        bad[key] = "unknown";
        assert(rejected(bad));
        bad[key] = false;
        assert(rejected(bad));
    }
    auto retired = sparse;
    retired["JKR"] = "true";
    assert(rejected(retired));
    retired["JKR"] = "false";
    assert(!parse_job(retired).attrs.interactions.models.uses_wada());
    auto dry = sparse;
    dry["attractionModel"] = "none";
    dry["Ha"] = 10.0;
    dry["h_min"] = 0.0;
    const auto dry_params = parse_job(dry).attrs.interactions;
    assert(dry_params.models.dry_linear() && dry_params.vdw.hamaker_constant == 0);
    dry["eta"] = 1.0;
    assert(rejected(dry));
    auto unsupported = sparse;
    unsupported["contactModel"] = "wada";
    unsupported["material"] = "quartz";
    unsupported["attractionModel"] = "vdw";
    assert(rejected(unsupported));

    // The input gap is a radius fraction. Only maxOverlap scales stiffness.
    auto tuned = sparse;
    tuned.update(json{{"u_s", 0.23}, {"u_r", 0.004}, {"cor", 0.55}, {"kin", 12.0},
                      {"kout", 3.0}, {"maxOverlap", 0.25}, {"kConsts", 2.0},
                      {"Ha", 3e-12}, {"h_min", 0.125}});
    const auto params = parse_job(tuned).attrs.interactions;
    assert(params.linear.sliding_friction == 0.23 && params.linear.rolling_friction == 0.004);
    assert(params.linear.coefficient_of_restitution == 0.55);
    assert(params.linear.loading_stiffness == 12 && params.linear.unloading_stiffness == 3);
    assert(params.linear.max_overlap_fraction == 0.25);
    assert(params.linear.stiffness_prefactor == 2.0 * (a.fourThirdsPiRho / (0.25 * 0.25)));
    assert(params.vdw.hamaker_constant == 3e-12);
    assert(params.vdw.min_effective_separation == 0.125 * 2e-5);
    tuned["h_min"] = 0.5;
    const auto wider = parse_job(tuned).attrs.interactions;
    assert(wider.linear.stiffness_prefactor == params.linear.stiffness_prefactor);
    assert(wider.vdw.min_effective_separation == 4 * params.vdw.min_effective_separation);

    sparse["contactModel"] = "wada";
    sparse["attractionModel"] = "none";
    assert(rejected(sparse)); // JKR material must be explicit with the supplied template.
    auto carbon = sparse;
    carbon["material"] = "amorphousCarbon";
    const auto carbon_params = parse_job(carbon).attrs.interactions;
    assert(carbon_params.models.uses_wada() && carbon_params.wada.material == amorphousCarbon);
    carbon["material"] = "unknown";
    assert(rejected(carbon));
    sparse["material"] = "quartz";
    auto welded_wada = sparse;
    welded_wada["weld"] = true;
    assert(rejected(welded_wada));
    auto eta_wada = sparse;
    eta_wada["eta"] = 1.0;
    assert(rejected(eta_wada));
    auto invalid_linear = tuned;
    invalid_linear["u_r"] = -0.01;
    assert(rejected(invalid_linear));
    sparse["lnSigma"] = 0.35;
    sparse["maxConnectedFails"] = 7;
    sparse["OMPthreads"] = 3;
    sparse["outputBufferFrames"] = 5;
    auto overridden = parse_job(sparse);
    assert(overridden.attrs.interactions.models.uses_wada());
    assert(get_interaction_models(folder).uses_wada());
    assert(overridden.attrs.interactions.wada.material == quartz);
    assert(overridden.attrs.interactions.models.attraction_model == AttractionModel::None);
    assert(overridden.attrs.lnSigma == 0.35 && overridden.attrs.maxConnectedFails == 7);
    assert(overridden.attrs.OMPthreads == 3 && overridden.attrs.output_buffer_frames == 5);
    for (const char* key : {"lnSigma", "maxConnectedFails", "OMPthreads", "outputBufferFrames"}) {
        auto invalid = sparse;
        invalid[key] = nullptr;
        assert(rejected(invalid));
        invalid[key] = -1;
        assert(rejected(invalid));
    }
    auto invalid = sparse;
    invalid["maxConnectedFails"] = 2.5;
    assert(rejected(invalid));
    invalid = sparse;
    invalid["radiiDistribution"] = "lognormal";
    invalid["lnSigma"] = 0;
    assert(rejected(invalid));
    invalid = sparse;
    invalid["output_folder"] = "default";
    assert(rejected(invalid));

    auto options = input;
    options["N"] = 8;
    options["OMPthreads"] = 2;
    options["output_folder"] = std::string(argv[1]);
    auto job = parse_job(options);
    assert(job.attrs.output_folder == folder && job.attrs.typeSim == BCCA);
    assert(job.attrs.OMPthreads == 2);
    // Old jobs can still supply retired keys. They no longer drive parsing.
    auto legacy_options = options;
    legacy_options["sigma"] = 0.29;
    legacy_options["Y"] = 2e12;
    legacy_options["dynamicTime"] = true;
    legacy_options["MPInodes"] = 32;
    legacy_options["radiiFraction"] = 2;
    legacy_options["cone"] = "unused";
    legacy_options["KEfactor"] = 0;
    for (const char* key : {"z0Rot", "z1Rot", "y0Rot", "y1Rot"})
        legacy_options[key] = 45;
    const auto previous = parse_job(legacy_options);
    assert(previous.attrs.dynamicTime);
    assert(previous.attrs.OMPthreads == 2 && previous.attrs.N == 8);
    assert(previous.attrs.scaleBalls == job.attrs.scaleBalls);

    options["dataSchema"] = "v2";
    assert(parse_job(options).attrs.output_buffer_frames == defaults.at("outputBufferFrames"));
    options.erase("outputBufferFrames");
    assert(parse_job(options).attrs.output_buffer_frames == defaults.at("outputBufferFrames"));
    for (const auto& invalid : json::array({0, -1, 1.5, true, "10", nullptr, 2147483648LL})) {
        options["outputBufferFrames"] = invalid;
        assert(rejected(options));
    }
    options["outputBufferFrames"] = 3;
    auto buffered = parse_job(options);
    Ball_group_attributes copied;
    copied = buffered.attrs;
    assert(copied.output_buffer_frames == 3);
    options["dataSchema"] = "legacy";
    options["outputBufferFrames"] = 0;
    assert(!parse_job(options).attrs.v2);
    options["simType"] = "collider";
    assert(parse_job(options).attrs.typeSim == collider);
    options["simType"] = "invalid";
    assert(rejected(options));
    options.erase("simType");
    assert(rejected(options));
    options["simType"] = "BPCA";
    options["N"] = -1;
    assert(rejected(options));
    options["N"] = 8;
    options["OMPthreads"] = 0;
    assert(rejected(options));
    options["OMPthreads"] = 1;
    options.erase("output_folder");
    assert(rejected(options));

    std::ofstream(folder + "input.json") << input;

    Ball_group source(2, interactions::linear_vdw);
    source.parse_input_file(folder);
    assert(source.attrs.typeSim == BCCA && !source.attrs.symmetric);
    assert(source.attrs.radiiDistribution == logNorm);
    assert(source.attrs.M_min == 3 && source.attrs.M_max == 15);
    assert(source.attrs.v_custom == 2.5 && source.attrs.weld);
    assert(source.attrs.data_type == 1);
    assert(!get_interaction_models(folder).uses_wada());
    assert(source.check_restart(folder) == 0);
    fs::create_directory(folder + "99_simData.csv"); // Directories are ignored.
    assert(source.check_restart(folder) == 0);

    Ball_group metadata;
    source.attrs.interactions.linear.loading_stiffness = 1.2345678901234567;
    source.attrs.interactions.linear.unloading_stiffness = 9.876543210987654;
    metadata.parse_meta_data(source.get_data_info());
    assert(metadata.attrs.steps == source.attrs.steps);
    assert(metadata.attrs.skip == source.attrs.skip);
    assert(metadata.attrs.dt == source.attrs.dt);
    assert(metadata.attrs.interactions.linear.loading_stiffness == source.attrs.interactions.linear.loading_stiffness);
    assert(metadata.attrs.interactions.linear.unloading_stiffness == source.attrs.interactions.linear.unloading_stiffness);

    for (int i = 0; i < 2; ++i) {
        source.pos[i] = {double(i * 3), double(i), 0};
        source.vel[i] = {0, double(i + 1), 0};
        source.w[i] = {0, 0, double(i)};
        source.group[i] = i;
    }
    source.getMass();
    source.sim_init_write(0);
    assert(source.check_restart(folder) == 1);
    assert(source.check_restart(folder, true) == 0);

    Ball_group loaded;
    loaded.parse_input_file(folder);
    loaded.loadSim(folder, "0_simData.csv", false);
    assert(loaded.attrs.num_particles == 2);
    assert(loaded.attrs.start_index == 1);
    assert(loaded.attrs.num_groups == 2);
    assert(loaded.rigid.pos.size() == 2);
    for (int i = 0; i < 2; ++i) {
        assert(loaded.R[i] == source.R[i]);
        assert(loaded.m[i] == source.m[i]);
        assert(loaded.moi[i] == source.moi[i]);
        assert(loaded.group[i] == source.group[i]);
        for (int k = 0; k < 3; ++k) {
            assert(loaded.pos[i][k] == source.pos[i][k]);
            assert(loaded.vel[i][k] == source.vel[i][k]);
            assert(loaded.w[i][k] == source.w[i][k]);
        }
    }
    std::ofstream(folder + "1_RELAXsimData.csv");
    assert(source.check_restart(folder, true) == 1);
    std::ofstream(folder + "timing.txt");
    assert(source.check_restart(folder) == 2);
    source.freeMemory();
    loaded.freeMemory();
    check_job_files(folder);
    std::cout << "Configuration, metadata, CSV round-trip, welded loading, and restart checks passed.\n";
    std::cout << "==============END CONFIGURATION AND IO TESTS==============\n"<<std::endl;

}
