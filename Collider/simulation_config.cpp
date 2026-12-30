// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "simulation_config.hpp"
#include "ball_group.hpp"
#include "../utilities/MPI_utilities.hpp"
#include "../utilities/json_io.hpp"
#include "../utilities/formatting.hpp"
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <cctype>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <limits>

namespace {
using nlohmann::json;

json load_defaults()
{
    const char* path = std::getenv("DECCO_DEFAULT_INPUT");
    if (!path || !*path) {
#ifdef DECCO_DEFAULT_INPUT_PATH
        path = DECCO_DEFAULT_INPUT_PATH;
#else
        path = "../default_files/default_input.json";
#endif
    }
    std::ifstream stream(path);
    if (!stream) throw std::runtime_error(std::string("Cannot open DECCO defaults: ") + path);
    try {
        auto defaults = json::parse(stream);
        if (!defaults.is_object()) throw std::invalid_argument("expected a JSON object");
        return defaults;
    } catch (const std::exception& error) {
        throw std::runtime_error(std::string("Invalid defaults in ") + path + ": " + error.what());
    }
}

int positive_integer(const json& inputs, const char* key)
{
    const auto& value = inputs.at(key);
    if (!value.is_number_integer() || value <= 0 || value > std::numeric_limits<int>::max())
        throw std::invalid_argument(std::string(key) + " must be a positive integer");
    return value.get<int>();
}

bool flag(const json& inputs, const char* key)
{
    const auto& value = inputs.at(key);
    if (value.is_boolean()) return value.get<bool>();
    if (value == "true" || value == "True" || value == "1") return true;
    if (value == "false" || value == "False" || value == "0") return false;
    throw std::invalid_argument(std::string("Expected true or false for ") + key);
}

InteractionModels parse_models(const json& input)
{
    // Old linear aggregate files can still carry an inert false flag.
    // Never silently run a retired JKR job with the default spring law.
    if (input.contains("JKR") && flag(input, "JKR"))
        throw std::invalid_argument("Remove JKR and specify contactModel and attractionModel explicitly");

    InteractionModels models;
    const auto& contact = input.at("contactModel");
    if (contact == "linearHysteretic") models.contact_model = ContactModel::LinearHysteretic;
    else if (contact == "wada") models.contact_model = ContactModel::Wada;
    else throw std::invalid_argument("Expected contactModel linearHysteretic or wada");

    const auto& attraction = input.at("attractionModel");
    if (attraction == "vdw") models.attraction_model = AttractionModel::VanDerWaals;
    else if (attraction == "none") models.attraction_model = AttractionModel::None;
    else throw std::invalid_argument("Expected attractionModel vdw or none");

    models.validate();
    return models;
}

// Keep the established input keys and convert scale factors once at job setup.
void parse_interactions(const json& inputs, Ball_group_attributes& attrs)
{
    auto& params = attrs.interactions;
    params.models = parse_models(inputs);
    if (params.models.uses_wada()) {
        const auto material = inputs.value("material", std::string{});
        if (material == "amorphousCarbon") params.wada.material = amorphousCarbon;
        else if (material == "quartz") params.wada.material = quartz;
        else throw std::invalid_argument("wada requires material amorphousCarbon or quartz");
    }

    auto& linear = params.linear;
    inputs.at("u_s").get_to(linear.sliding_friction);
    inputs.at("u_r").get_to(linear.rolling_friction);
    inputs.at("cor").get_to(linear.coefficient_of_restitution);
    inputs.at("kin").get_to(linear.loading_stiffness);
    inputs.at("kout").get_to(linear.unloading_stiffness);
    inputs.at("maxOverlap").get_to(linear.max_overlap_fraction);
    const double fraction = linear.max_overlap_fraction;
    if (!(fraction > 0) || !std::isfinite(fraction))
        throw std::invalid_argument("maxOverlap must be positive");
    linear.stiffness_prefactor = inputs.at("kConsts").get<double>() *
                                 (attrs.fourThirdsPiRho / (fraction * fraction));

    inputs.at("Ha").get_to(params.vdw.hamaker_constant);
    params.vdw.min_effective_separation = inputs.at("h_min").get<double>() * attrs.scaleBalls;
}
} // namespace

nlohmann::json simulation_config::resolved_input(const std::string& directory, bool job)
{
    // Hold one defaults snapshot across all stages. Read each requested job separately.
    static const auto defaults = load_defaults();
    const auto input = json_io::read_input(directory);
    if (!input.is_object()) throw std::invalid_argument("Expected an input.json object");
    if (job && (!input.contains("simType") || !input.contains("output_folder")))
        throw std::invalid_argument("Job requires explicit simType and output_folder");

    auto merged = defaults;
    merged.update(input); // A supplied null is an invalid value, never a request to inherit.
    for (auto it = merged.begin(); it != merged.end(); ) {
        if (!it.key().empty() && it.key().front() == '_') it = merged.erase(it);
        else ++it;
    }
    return merged;
}

void simulation_config::parse_input_file(Ball_group_attributes& attrs, std::string location, bool job)
{
    MPIsafe_print(std::cerr, "Parsing input file: " + location + "input.json\n");
    const auto inputs = resolved_input(location, job);
    if (!inputs.at("output_folder").is_string() || inputs.at("output_folder") == "" ||
        inputs.at("output_folder") == "default")
        throw std::invalid_argument("Expected an explicit output_folder");
    inputs.at("output_folder").get_to(attrs.output_folder);
    if (job && attrs.output_folder.back() != '/') attrs.output_folder += '/';
    inputs.at("data_directory").get_to(attrs.data_directory);
    attrs.random_folder_template = inputs.value("random_folder_template", std::string{});
    const auto kind = inputs.at("simType").get<std::string>();
    if (kind == "BPCA") attrs.typeSim = BPCA;
    else if (kind == "BCCA") attrs.typeSim = BCCA;
    else if (kind == "BAPA") attrs.typeSim = BAPA;
    else if (kind == "collider") attrs.typeSim = collider;
    else if (kind == "relax") attrs.typeSim = relax;
    else if (kind == "custom") attrs.typeSim = custom;
    else if (job) throw std::invalid_argument("Unknown simType: " + kind);

    attrs.symmetric = flag(inputs, "symmetric");
    attrs.weld = flag(inputs, "weld");
    if (attrs.typeSim == relax) inputs.at("relaxIndex").get_to(attrs.relax_index);
    const auto& schema = inputs.at("dataSchema");
    if (schema != "legacy" && schema != "v2")
        throw std::invalid_argument("Expected legacy or v2 for dataSchema");
    attrs.v2 = schema == "v2";
    if (attrs.v2) attrs.output_buffer_frames = positive_integer(inputs, "outputBufferFrames");
    const auto& format = inputs.at("dataFormat");
    if (format == "h5" || format == "hdf5") attrs.data_type = 0;
    else if (format == "csv") attrs.data_type = 1;
    else throw std::invalid_argument("Expected csv, h5 or hdf5 for dataFormat");

    auto distribution = inputs.at("radiiDistribution").get<std::string>();
    std::transform(distribution.begin(), distribution.end(), distribution.begin(),
                   [](unsigned char ch) { return std::tolower(ch); });
    if (distribution == "lognormal" || distribution == "lognorm") attrs.radiiDistribution = logNorm;
    else if (distribution == "const" || distribution == "constant") attrs.radiiDistribution = constant;
    else throw std::invalid_argument("Unknown radiiDistribution: " + distribution);

    const auto& width = inputs.at("lnSigma");
    if (!width.is_number() || !std::isfinite(width.get<double>()) || width < 0 ||
        (attrs.radiiDistribution == logNorm && width == 0))
        throw std::invalid_argument("lnSigma must be nonnegative and positive for lognormal radii");
    attrs.lnSigma = width.get<double>();
    attrs.maxConnectedFails = positive_integer(inputs, "maxConnectedFails");
    attrs.OMPthreads = positive_integer(inputs, "OMPthreads");

    inputs.at("N").get_to(attrs.N);
    if (job && (attrs.typeSim == BPCA || attrs.typeSim == BCCA || attrs.typeSim == BAPA)
            && (attrs.N < 0 || (attrs.v2 && attrs.N == 0)))
        throw std::invalid_argument("Invalid growth target N");
    if (job && attrs.typeSim == relax && attrs.relax_index <= 0)
        throw std::invalid_argument("Expected positive relaxIndex");
    inputs.at("M").get_to(attrs.M);
    attrs.M_min = attrs.M_max = -1;
    if (attrs.M < 0)
    {
        std::string temp_m_range;
        inputs.at("M_range").get_to(temp_m_range);
        if (temp_m_range != "")
        {
            char colon;
            std::stringstream ss(temp_m_range);
            ss >> attrs.M_min >> colon >> attrs.M_max;

            if (!(ss && colon == ':'))
                throw std::invalid_argument("Expected two integers separated by a colon in M_range");
        }
    }

    attrs.dynamicTime = flag(inputs, "dynamicTime");
    inputs.at("G").get_to(attrs.G);
    inputs.at("density").get_to(attrs.density);
    inputs.at("simTimeSeconds").get_to(attrs.simTimeSeconds);
    inputs.at("timeResolution").get_to(attrs.timeResolution);
    attrs.fourThirdsPiRho = 4. / 3. * pi * attrs.density;
    inputs.at("scaleBalls").get_to(attrs.scaleBalls);
    parse_interactions(inputs, attrs);

    // Collision setup resolves eta and temperature after the masses are known.
    inputs.at("temp").get_to(attrs.temp);
    inputs.at("eta").get_to(attrs.eta);

    std::string temp_v_custom = "";
    inputs.at("v_custom").get_to(temp_v_custom);
    if (temp_v_custom == std::string("default") || temp_v_custom == "")
    {
        attrs.v_custom = -1;
    }
    else
    {
        attrs.v_custom = std::stod(temp_v_custom);
    }

    inputs.at("impactParameter").get_to(attrs.impactParameter);

    inputs.at("properties").get_to(attrs.properties);
    inputs.at("genBalls").get_to(attrs.genBalls);
    inputs.at("attempts").get_to(attrs.attempts);
    inputs.at("skip").get_to(attrs.skip);
    inputs.at("steps").get_to(attrs.steps);
    inputs.at("dt").get_to(attrs.dt);

    std::string temp_spaceRange;
    inputs.at("spaceRange").get_to(temp_spaceRange);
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

    std::string temp_spaceRangeIncrement;
    inputs.at("spaceRangeIncrement").get_to(temp_spaceRangeIncrement);
    if (temp_spaceRangeIncrement == std::string("default"))
    {
        attrs.spaceRangeIncrement = attrs.scaleBalls * 3;
    }
    else
    {
        attrs.spaceRangeIncrement = std::stod(temp_spaceRangeIncrement);
    }

    inputs.at("simTimeElapsed").get_to(attrs.simTimeElapsed);
    inputs.at("projectileName").get_to(attrs.projectileName);
    inputs.at("targetName").get_to(attrs.targetName);
}

InteractionModels simulation_config::get_interaction_models(const std::string folder)
{
    return parse_models(resolved_input(folder));
}

void simulation_config::validate_state(Ball_group& O)
{
    const auto& linear = O.attrs.interactions.linear;
    const auto& vdw = O.attrs.interactions.vdw;
    std::cerr << std::flush;
    MPIsafe_barrier();
    if (getRank() == 0)
    {
        formatting::title_bar("SAFETY CHECKS");
        std::cerr<<std::flush;
    }
    MPIsafe_barrier();

    if (O.attrs.output_folder == "")
    {
        fprintf(stderr, "\noutput_folder NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.data_directory == "")
    {
        fprintf(stderr, "\ndata_directory NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.soc <= 0) {
        fprintf(stderr, "\nSOC NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.v_collapse <= 0) {
        fprintf(stderr, "\nv_collapse NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (!O.attrs.skip || (!O.attrs.v2 && O.attrs.skip == 1)) {
        fprintf(stderr, "\nSKIP NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.radiiDistribution != constant && O.attrs.radiiDistribution != logNorm) {
        fprintf(stderr, "\nradiiDistribution NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.typeSim != BPCA && O.attrs.typeSim != BCCA && O.attrs.typeSim != collider && O.attrs.typeSim != relax && O.attrs.typeSim != BAPA) {
        fprintf(stderr, "\ntypeSim NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (!O.attrs.interactions.models.uses_wada() && linear.loading_stiffness < 0) {
        fprintf(stderr, "\nSPRING CONSTANT IN NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (!O.attrs.interactions.models.uses_wada() && linear.unloading_stiffness < 0) {
        fprintf(stderr, "\nSPRING CONSTANT OUT NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.density < 0) {
        fprintf(stderr, "\ndensity NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (linear.sliding_friction < 0) {
        fprintf(stderr, "\nu_s NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (linear.rolling_friction < 0) {
        fprintf(stderr, "\nu_r NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (linear.coefficient_of_restitution < 0) {
        fprintf(stderr, "\ncor NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.simTimeSeconds < 0) {
        fprintf(stderr, "\nsimTimeSeconds NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.timeResolution < 0) {
        fprintf(stderr, "\ntimeResolution NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.fourThirdsPiRho < 0) {
        fprintf(stderr, "\nfourThirdsPiRho NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.scaleBalls < 0) {
        fprintf(stderr, "\nscaleBalls NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (linear.max_overlap_fraction < 0) {
        fprintf(stderr, "\nmaxOverlap NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (linear.stiffness_prefactor < 0) {
        fprintf(stderr, "\nkConsts NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (vdw.hamaker_constant < 0) {
        fprintf(stderr, "\nHa NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.genBalls < 0) {
        fprintf(stderr, "\ngenBalls NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if ((O.attrs.typeSim == BPCA) && O.attrs.N < 0) {
        fprintf(stderr, "\nN NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.typeSim == relax && O.attrs.relax_index < 0) {
        fprintf(stderr, "\nrestart_index NOT SET and in relax mode\n");
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.attempts < 0) {
        fprintf(stderr, "\nattempts NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.spaceRange < 0) {
        fprintf(stderr, "\nspaceRange NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.spaceRangeIncrement < 0) {
        fprintf(stderr, "\nspaceRangeIncrement NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (vdw.min_effective_separation < 0) {
        fprintf(stderr, "\nh_min NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.properties < 0) {
        fprintf(stderr, "\nproperties NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.dt <= 0) {
        fprintf(stderr, "\nDT NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.steps == 0) {
        fprintf(stderr, "\nSTEPS NOT SET for rank %1d\n",getRank());
        MPIsafe_exit(EXIT_FAILURE);
    }

    if (O.attrs.initial_radius <= 0) {
        fprintf(stderr, "\nCluster initialRadius not set\n");
        MPIsafe_exit(EXIT_FAILURE);
    }

    for (int Ball = 0; Ball < O.attrs.num_particles; Ball++) {
        if (O.pos[Ball].norm() < vec3(1e-10, 1e-10, 1e-10).norm()) {
            fprintf(stderr, "\nA ball position is [0,0,0]. Possibly didn't initialize positions properly for rank %1d\n",getRank());
            MPIsafe_exit(EXIT_FAILURE);
        }

        if (O.acc[Ball].norm() < vec3(1e-10, 1e-10, 1e-10).norm() && !O.attrs.weld)//In the case of weld, if there is only one group there will be no forces.
        {
            fprintf(stderr, "\nA balls acc is [0,0,0]. Possibly didn't initialize acceleration properly for rank %1d\n",getRank());
        }

        if (O.R[Ball] <= 0) {
            fprintf(stderr, "\nA balls radius <= 0 for rank %1d\n",getRank());
            MPIsafe_exit(EXIT_FAILURE);
        }

        if (O.m[Ball] <= 0) {
            fprintf(stderr, "\nA balls mass <= 0 for rank %1d\n",getRank());
            MPIsafe_exit(EXIT_FAILURE);
        }

        if (O.moi[Ball] <= 0) {
            fprintf(stderr, "\nA balls moi <= 0 for rank %1d\n",getRank());
            MPIsafe_exit(EXIT_FAILURE);
        }
    }

    fprintf(stderr, "SAFETY PASSED rank %1d\n",getRank());
    fflush(stderr);

    MPIsafe_barrier();
}
