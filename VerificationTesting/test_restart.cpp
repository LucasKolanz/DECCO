#include "../Collider/ball_group.hpp"
#include "../Collider/simulation_restart.hpp"
#include "../Collider/simulation_runner.hpp"
#include "../data/v2_csv.hpp"
#ifdef HDF5_ENABLE
#include "../data/v2_hdf5.hpp"
#endif
#include "../utilities/random_engine.hpp"
#include "../utilities/random_sampling.hpp"
#include <iostream>
#include "../utilities/MPI_utilities.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <fstream>
#include <cstring>
#include <sstream>
#include <limits>

namespace {
using namespace decco::io;
using simulation_restart::save;
using simulation_restart::resume;

template<class F> void fails(F f)
{
    try { f(); }
    catch (const std::runtime_error&) { return; }
    assert(false && "Expected restart failure");
}

void configure(Ball_group& s)
{
    auto& a = s.attrs;
    a.dt = 0.125;
    a.skip = 2;
    a.steps = 100;
    a.simTimeElapsed = 0;
    a.OMPthreads = 1;
    a.G = 0;
    a.interactions.vdw.hamaker_constant = 0;
    a.interactions.linear.sliding_friction = 0;
    a.interactions.linear.rolling_friction = 0;
    a.interactions.linear.loading_stiffness = 8;
    a.interactions.linear.unloading_stiffness = 4;
    a.interactions.vdw.min_effective_separation = 1;
    a.num_particles_added = 2;
    s.pos[1].x = 2.5;
    s.vel[0].x = 0.25;
    s.vel[1].x = -0.25;
    s.distances[0] = 2.5;
    s.acc[1].x = -0.5;
    s.aacc[0].z = 0.125;
}

using Rows = std::vector<std::string>;

Rows records(const std::string& file)
{
    std::ifstream in(file);
    Rows rows;
    for (std::string line; std::getline(in, line); ) rows.push_back(line);
    assert(rows.back().rfind("checksum,", 0) == 0);
    rows.pop_back();
    return rows;
}

// Recompute the trailer independently so rejection cannot rely on a stale checksum.
void publish(const std::string& file, const Rows& rows)
{
    if (!getRank()) {
        std::ofstream out(file, std::ios::binary);
        Step hash = 14695981039346656037ULL;
        for (const auto& row : rows) {
            out << row << '\n';
            for (unsigned char c : row + "\n") hash = (hash ^ c)*1099511628211ULL;
        }
        out << "checksum," << hash << '\n';
    }
    MPIsafe_barrier();
}

Rows split(const std::string& row)
{
    std::istringstream in(row);
    Rows fields;
    for (std::string field; std::getline(in, field, ','); ) fields.push_back(field);
    return fields;
}

// Construct an old checkpoint from the shared boundary, RNG and history rows.
// The V1 header, retired slots and positional physics layout are test-owned.
Rows legacy_records(const Rows& rows, bool wada)
{
    const auto h = split(rows.at(0)), s = split(rows.at(3)), p = split(rows.at(5));
    const auto l = split(rows.at(7)), v = split(rows.at(8));
    assert(h.size() == 7 && h[0] == "DECCO_RESTART_V2");
    assert(s.size() == 8 && p.size() == 3 && l.size() == 8 && v.size() == 3);
    assert(rows[6] == (wada ? "interactions,1,wada,none,0" :
                              "interactions,1,linearHysteretic,vdw,0"));
    Rows old{
        "DECCO_RESTART_V1,"+h[1]+","+h[2]+","+h[3]+","+h[4]+","+h[5]+
            (wada ? ",0,1," : ",0,0,")+h[6],
        rows[1], rows[2],
        "stage,"+s[1]+","+s[2]+","+s[3]+","+s[4]+",7,"+s[5]+","+s[6]+","+s[7],
        rows[4],
        "physics,"+l[6]+","+l[7]+","+p[1]+","+v[1]+","+v[2]+","+l[2]+","+l[3]+
            ",1,0,0,"+l[1]+","+p[2]+",0,0"
    };
    old.insert(old.end(), rows.begin()+9, rows.end());
    return old;
}

void compatibility(const std::string& base, bool wada)
{
    const auto file = base+"restart.csv", path = base+"trajectory.csv";
    Ball_group source(2, wada ? interactions::wada : interactions::linear_vdw);
    configure(source);
    if (wada) {
        source.wada.q[1].y = 0.5;
        source.wada.n_hats[1].z = -0.75;
    }
    std::unique_ptr<Writer> writer;
    if (!getRank()) writer = create_v2_csv(path, 2);
    save(source, 0, writer.get());
    writer.reset();
    MPIsafe_barrier();
    Rows current;
    if (!getRank()) current = records(file);
    Ball_group target;
    target.attrs.interactions.models = source.attrs.interactions.models;
    target.attrs.interactions.linear.max_overlap_fraction = 0.125;
    target.attrs.interactions.linear.stiffness_prefactor = 27;
    const auto rng = random_engine::serialize_rng_state();
    auto reject = [&](int index, const std::string& row) {
        auto invalid = current;
        if (!getRank()) invalid.at(index) = row;
        publish(file, invalid);
        fails([&]{ resume(target, path); });
        assert(!target.attrs.allocated && random_engine::serialize_rng_state() == rng);
        MPIsafe_barrier();
    };
    reject(0, "DECCO_RESTART_V9,1,1,2,1,0,0");
    reject(6, wada ? "interactions,2,wada,none,0" : "interactions,2,linearHysteretic,vdw,0");
    reject(6, wada ? "interactions,1,wada,vdw,0" : "interactions,1,linearHysteretic,none,0");
    reject(6, wada ? "interactions,1,wada,none,1" : "interactions,1,linearHysteretic,vdw,1");
    reject(7, "linear,0,0");
    if (wada) reject(15, "contact,0"); // Truncated Wada history.

    publish(file, getRank() ? Rows{} : legacy_records(current, wada));
    // A valid V1 archive must reject the opposite model before adopting state.
    Ball_group incompatible;
    incompatible.attrs.interactions.models = wada ? interactions::linear_vdw : interactions::wada;
    fails([&]{ resume(incompatible, path); });
    assert(!incompatible.attrs.allocated && incompatible.wada.matches(0, 0));
    assert(random_engine::serialize_rng_state() == rng);
    MPIsafe_barrier();
    writer = resume(target, path);
    const auto& l = target.attrs.interactions.linear;
    assert(l.max_overlap_fraction == 0.125 && l.stiffness_prefactor == 27);
    assert(l.loading_stiffness == 8 && l.unloading_stiffness == 4);
    assert(target.attrs.interactions.vdw.min_effective_separation == 1);
    assert(target.distances[0] == 2.5);
    if (wada) assert(target.wada.q[1].y == 0.5 && target.wada.n_hats[1].z == -0.75);
    target.attrs.simTimeElapsed = target.attrs.dt;
    save(target, 1, writer.get());
    writer.reset();
    if (!getRank()) assert(records(file).front().rfind("DECCO_RESTART_V2,", 0) == 0);
    MPIsafe_barrier();
    Ball_group upgraded;
    upgraded.attrs.interactions.models = source.attrs.interactions.models;
    writer = resume(upgraded, path);
    assert(upgraded.attrs.start_step == 2);
    assert(upgraded.attrs.interactions.linear.stiffness_prefactor == 27);
    if (wada) assert(upgraded.wada.q[1].y == 0.5 && upgraded.wada.n_hats[1].z == -0.75);
}

void round_trip(const std::string& base, bool h5, std::size_t capacity,
                InteractionModels models = interactions::linear_vdw)
{
    const auto path = base + (h5 ? "data.h5" : "trajectory.csv");
    Ball_group original(2, models), restored;
    restored.attrs.interactions.models = models;
    configure(original);
    original.attrs.interactions.linear.max_overlap_fraction = 0.015625;
    original.attrs.interactions.linear.stiffness_prefactor = 123.5;
    original.attrs.dynamicTime = true;
    original.attrs.interactions.linear.coefficient_of_restitution = 0.375;
    original.attrs.interactions.linear.sliding_friction = 0.125;
    original.attrs.interactions.linear.rolling_friction = 0.0625;
    original.attrs.interactions.vdw.hamaker_constant = 0.25;
    original.attrs.density = 2.25;
    original.attrs.isConnectedFails = 2;
    random_engine::seed_generators(101);
    std::unique_ptr<Writer> writer;
    if (!getRank()) {
#ifdef HDF5_ENABLE
        if (h5) writer = create_v2_hdf5(path, 2, capacity);
        else
#endif
        writer = create_v2_csv(path, 2);
    }
    save(original, 0, writer.get());
    random_sampling::rand_vec3(1);
    original.attrs.simTimeElapsed = 0.25;
    original.velh[1].y = -3;
    original.wh[1].x = 4;
    save(original, 2, writer.get(), Energy{1,2,3,4,5});
    const auto expected = random_engine::random_gaussian();
    if (!getRank()) {
        // A subsequent output reached disk but its checkpoint did not.
        Frame extra{4,0.5,{{0,0,{},{},{}},{1,0,{},{},{}}},std::nullopt};
        writer->append_frame(extra);
        writer->flush();
        writer.reset();
        if (!h5) {
            std::ofstream(path, std::ios::app) << "6,0.";
            std::ofstream(base+"energy.csv", std::ios::app) << "6,";
        }
        std::ofstream(base+"restart.csv.tmp") << "partial";
    }
    MPIsafe_barrier();
    random_engine::seed_generators(999);
    writer = resume(restored, path);
    assert(restored.attrs.interactions.models.attraction_model == models.attraction_model);
    assert(random_engine::random_gaussian() == expected);
    const auto& linear = restored.attrs.interactions.linear;
    assert(linear.max_overlap_fraction == 0.015625 && linear.stiffness_prefactor == 123.5);
    assert(linear.loading_stiffness == 8 && linear.unloading_stiffness == 4);
    assert(restored.attrs.interactions.vdw.min_effective_separation == 1);
    assert(restored.wada.matches(0, 0));
    assert(restored.attrs.dynamicTime && restored.attrs.isConnectedFails == 2);
    assert(restored.attrs.interactions.linear.coefficient_of_restitution == 0.375 && restored.attrs.density == 2.25);
    assert(restored.attrs.interactions.linear.sliding_friction == 0.125);
    assert(restored.attrs.interactions.linear.rolling_friction == 0.0625);
    assert(restored.attrs.interactions.vdw.hamaker_constant == 0.25);
    assert(restored.attrs.start_step == 3 && restored.attrs.simTimeElapsed == 0.25);
    assert(restored.attrs.num_particles_added == 2 && restored.attrs.skip == 2);
    assert(restored.velh[1].y == -3 && restored.wh[1].x == 4);
    assert(restored.acc[1].x == -0.5 && restored.aacc[0].z == 0.125);
#ifndef GPU_ENABLE
    simulation_runner::step(original, 3, false);
    simulation_runner::step(restored, 3, false);
    for (int i=0; i<2; ++i) for (int k=0; k<3; ++k) {
        assert(original.pos[i][k] == restored.pos[i][k]);
        assert(original.vel[i][k] == restored.vel[i][k]);
        assert(original.w[i][k] == restored.w[i][k]);
    }
#endif
    restored.attrs.simTimeElapsed = 0.375;
    save(restored, 3, writer.get());
    if (!getRank()) {
        writer.reset();
        std::unique_ptr<Reader> reader;
#ifdef HDF5_ENABLE
        if (h5) reader = open_v2_hdf5(path);
        else
#endif
        reader = open_v2_csv(path);
        assert(reader->frame_count() == 3);
        assert(reader->read_frame(1).energy->total == 3);
        assert(reader->read_last_frame().step == 3);
        std::ofstream(base+"checkpoint.txt");
    }
    MPIsafe_barrier();
    fails([&]{ resume(restored,path); });
    if (!getRank()) {
        fs::remove(base+"checkpoint.txt");
        std::ofstream(base+"restart.csv", std::ios::app) << "damage";
    }
    MPIsafe_barrier();
    const auto before = random_engine::serialize_rng_state();
    fails([&]{ resume(restored,path); });
    assert(random_engine::serialize_rng_state() == before);
    assert(restored.attrs.simTimeElapsed == 0.375);
}

#ifndef GPU_ENABLE
// Advance a live, sliding contact across a checkpoint. A fresh force
// initialization on resume would lose the accumulated tangential displacement.
void wada_continuation(const std::string& path, materials material)
{
    Ball_group source(2, interactions::wada), restored;
    configure(source);
    source.attrs.interactions.wada.material = material;
    source.attrs.dt = 1e-13;
    source.R[0] = source.R[1] = 1e-5;
    source.JKRpropertiesInit(material);
    source.setMass();
    for (int i = 0; i < 2; ++i)
        source.moi[i] = 0.4 * source.m[i] * source.R[i] * source.R[i];
    source.JKRreducedInit();
    source.pos[1] = {2e-5 - 1e-9, 0, 0};
    source.vel[1].y = 1.0;
    source.distances[0] = source.pos[1].x;
    source.init_conditions_JKR();
    std::unique_ptr<Writer> writer;
    if (!getRank()) writer = create_v2_csv(path, 2);
    save(source, 0, writer.get());
    for (int i = 1; i <= 2; ++i) source.sim_one_step_JKR(i, false);
    source.attrs.simTimeElapsed = 2 * source.attrs.dt;
    save(source, 2, writer.get());
    writer.reset();
    MPIsafe_barrier();

    restored.attrs.interactions.models = interactions::wada;
    restored.attrs.interactions.wada.material = material;
    writer = resume(restored, path);
    assert(restored.attrs.start_step == 3);
    assert(std::isfinite(source.w[0].z) && source.w[0].z != 0.0);
    for (int step = 3; step <= 5; ++step) {
        source.sim_one_step_JKR(step, false);
        restored.sim_one_step_JKR(step, false);
        for (int i = 0; i < 2; ++i) {
            const auto& a = source.wada.q[i];
            const auto& b = restored.wada.q[i];
            assert(a.w == b.w && a.x == b.x && a.y == b.y && a.z == b.z);
            for (int k = 0; k < 3; ++k) {
                assert(source.pos[i][k] == restored.pos[i][k]);
                assert(source.vel[i][k] == restored.vel[i][k]);
                assert(source.w[i][k] == restored.w[i][k]);
                assert(source.wada.n_hats[i][k] == restored.wada.n_hats[i][k]);
            }
        }
    }
}
#endif

void contact_history(const std::string& path)
{
    Ball_group s(3, interactions::wada);
    configure(s);
    s.attrs.weld = true;
    s.allocate_weld_group(2);
    s.group[2] = 1;
    s.rigid.mass[1] = 3;
    s.rigid.offset_body[2].y = 4;
    s.rigid.moi_inv_body[1][2].x = 0.25;
    s.rigid.wh[0].z = -5;
    s.attrs.interactions.wada.material = quartz;
    s.wada.q[1].w = -0.25;
    s.wada.q[1].x = 0.375;
    s.wada.q[1].y = 0.625;
    s.wada.q[1].z = -0.875;
    s.wada.nu[1] = 0.11;
    s.wada.G[1] = 12;
    s.wada.E[1] = 13;
    s.wada.gamma[1] = 14;
    s.wada.density[1] = 15;
    s.wada.a0[1] = 16;
    s.wada.reducedE[1] = 17;
    s.wada.reducedG[1] = 18;
    s.wada.reducedGstar[1] = 19;
    s.wada.reducedGamma[1] = 20;
    const Step sentinel = 0x7ff8000000000123ULL;
    s.wada.reducedR[1] = 0.4;
    for (int i=0; i<3; ++i) {
        s.distances[i] = i%getSize() == getRank() ? i+1 : -1;
        s.wada.n_hats[2*i].x = i%getSize() == getRank() ? i+2 : -1;
        s.wada.n_hats[2*i].y = -0.0;
        s.wada.n_hats[2*i].z = i+3;
        s.wada.n_hats[2*i+1].x = i+4;
        s.wada.n_hats[2*i+1].y = i+5;
        std::memcpy(&s.wada.n_hats[2*i+1].z, &sentinel, sizeof sentinel);
    }
    const Step large = (Step{1} << 53) + 1;
    s.attrs.steps = large + 10;
    std::unique_ptr<Writer> writer;
    if (!getRank()) writer = create_v2_csv(path,3);
    save(s,large,writer.get());
    writer.reset();
    MPIsafe_barrier();
    Ball_group restored;
    fails([&]{ resume(restored,path); });
    restored.attrs.interactions.wada.material = quartz;
    restored.attrs.weld = true;
    fails([&]{ resume(restored,path); }); // Matching weld state, different contact model.
    restored.attrs.interactions.models = interactions::wada;
    writer = resume(restored,path);
    assert(restored.attrs.start_step == large+1);
    const auto& w = restored.wada;
    assert(w.q[1].w == -0.25 && w.q[1].y == 0.625 && w.q[1].z == -0.875);
    assert(w.nu[1] == 0.11 && w.G[1] == 12 && w.E[1] == 13);
    assert(w.gamma[1] == 14 && w.density[1] == 15 && w.a0[1] == 16);
    assert(w.reducedE[1] == 17 && w.reducedG[1] == 18 && w.reducedGstar[1] == 19);
    assert(w.reducedGamma[1] == 20);
    assert(restored.wada.q[1].x == 0.375 && restored.wada.reducedR[1] == 0.4);
    for (int i=0; i<3; ++i) {
        assert(restored.distances[i] == i+1 && restored.wada.n_hats[2*i].x == i+2);
        assert(std::signbit(w.n_hats[2*i].y) && w.n_hats[2*i].z == i+3);
        assert(w.n_hats[2*i+1].x == i+4 && w.n_hats[2*i+1].y == i+5);
        Step bits;
        std::memcpy(&bits, &w.n_hats[2*i+1].z, sizeof bits);
        assert(bits == sentinel);
    }
    assert(restored.rigid.mass[1] == 3 && restored.rigid.wh[0].z == -5);
    assert(restored.rigid.offset_body[2].y == 4);
    assert(restored.rigid.moi_inv_body[1][2].x == 0.25);
}
}

int main(int argc, char** argv)
{
#ifdef MPI_ENABLE
    MPI_Init(&argc,&argv);
#endif
    assert(argc == 2);
    const auto dir = std::string(argv[1]) + "/";
    round_trip(dir+"2_",false,0);
    round_trip(dir+"dry_2_",false,0,interactions::linear_none);
    compatibility(dir+"linear_2_", false);
    compatibility(dir+"wada_2_", true);
    contact_history(dir+"3_trajectory.csv");
#ifndef GPU_ENABLE
    if (getSize() == 1) {
        wada_continuation(dir+"carbon_2_trajectory.csv", amorphousCarbon);
        wada_continuation(dir+"quartz_2_trajectory.csv", quartz);
    }
#endif
#ifdef HDF5_ENABLE
    round_trip(dir+"fixed_2_",true,5);
    round_trip(dir+"extend_2_",true,0);
#endif
    MPIsafe_print(std::cout,"Restart checks passed\n");
#ifdef MPI_ENABLE
    MPI_Finalize();
#endif
}
