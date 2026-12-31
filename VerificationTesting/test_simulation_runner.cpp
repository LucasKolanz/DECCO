// Short CPU orchestration fixtures with temporary CSV output; no contact events.
#include "../Collider/ball_group.hpp"
#include "../Collider/simulation_runner.hpp"
#include "../Collider/interactions/interaction_dispatch.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
#include <stdexcept>

namespace {
void model_dispatch()
{
    using namespace interactions;
    for (auto models : {linear_vdw, linear_none, wada}) {
        int calls = 0;
        const auto selected = dispatch(models, [&](auto physics) {
            using Selected = decltype(physics);
            ++calls;
            assert(Selected::contact == models.contact_model);
            assert(Selected::attraction == models.attraction_model);
            Selected::check_input(models);
            bool changed = false;
            try { Selected::check_input(models.dry_linear() ? linear_vdw : linear_none); }
            catch (const std::invalid_argument&) { changed = true; }
            assert(changed);
            return Selected::contact;
        });
        assert(selected == models.contact_model && calls == 1);
    }
    bool rejected = false;
    try {
        dispatch({ContactModel::Wada, AttractionModel::VanDerWaals}, [](auto) { assert(false); });
    } catch (const std::invalid_argument&) { rejected = true; }
    assert(rejected);
}

void near(double actual, double expected)
{
    assert(std::isfinite(actual));
    assert(std::abs(actual-expected)<1e-12);
}
void setup(Ball_group& b, const std::string& folder, int steps, int skip)
{
    fs::create_directories(folder);
    b.attrs.output_folder=folder+"/";
    b.attrs.data_type=1;
    b.attrs.typeSim=collider;
    b.attrs.interactions.models = interactions::linear_vdw;
    b.attrs.weld=false;
    b.attrs.debug=false;
    b.attrs.steps=steps;
    b.attrs.skip=skip;
    b.attrs.dt=0.1;
    b.attrs.simTimeSeconds=steps*0.1;
    b.attrs.timeResolution=skip*0.1;
    b.attrs.simTimeElapsed=0;
    b.attrs.OMPthreads=2;
    b.attrs.num_writes=9;
    b.attrs.isConnectedFails=2;
    b.attrs.maxConnectedFails=5;
    b.attrs.G = 0;
    b.attrs.interactions.vdw.hamaker_constant = 0;
    b.attrs.interactions.linear.sliding_friction = 0;
    b.attrs.interactions.linear.rolling_friction = 0;
    b.attrs.interactions.linear.loading_stiffness=b.attrs.interactions.linear.unloading_stiffness=8;
    b.attrs.interactions.vdw.min_effective_separation=1;
    b.KE=b.PE=0; b.mom=b.ang_mom={0,0,0};
    for (int i=0; i<b.attrs.num_particles; ++i) {
        b.group[i]=0;
        b.pos[i]={3.0*i,1,0};
        b.vel[i]=b.velh[i]={2,0,0};
        b.w[i]=b.wh[i]=b.acc[i]=b.aacc[i]={0,0,0};
    }
    b.init_data(0);
    b.buffers.particles.assign(bufferlines*b.data->getWidth("simData"),-99);
    b.buffers.energy.assign(bufferlines*b.data->getWidth("energy"),-88);
}
bool checkpoint_exists(const std::string& folder)
{
    for (const auto& entry : fs::directory_iterator(folder))
        if (entry.path().filename().string().find("checkpoint.txt")!=std::string::npos) return true;
    return false;
}
void cadence(const std::string& folder, unsigned long long start, int stop,
             int skip, bool debug, double elapsed, const std::vector<int>& recorded,
             const std::vector<double>& times)
{
    Ball_group b(1, interactions::linear_vdw);
    setup(b,folder,stop,skip);
    b.attrs.debug=debug;
    b.attrs.simTimeElapsed=elapsed;
    const bool ok=debug ? simulation_runner::run(b,start) : b.sim_looper(start);
    assert(ok);
    assert(b.attrs.OMPthreads==2 && b.attrs.world_rank==0 && b.attrs.world_size==1);
    assert(b.attrs.num_pairs==0 && b.attrs.isConnectedFails==0);
    assert(b.attrs.num_writes==recorded.size());
    const int width=b.data->getWidth("simData"), ew=b.data->getWidth("energy");
    for (std::size_t row=0; row<recorded.size(); ++row) {
        const int p=row*width, e=row*ew;
        near(b.buffers.particles[p],0.2*(recorded[row]-start+1));
        near(b.buffers.particles[p+1],1);
        near(b.buffers.particles[p+7],2); // vx
        near(b.buffers.energy[e],times[row]);
        near(b.buffers.energy[e+1],0); // PE
        near(b.buffers.energy[e+2],2); // KE
        near(b.buffers.energy[e+3],2); // Total energy
        near(b.buffers.energy[e+4],2); // |P|
        near(b.buffers.energy[e+5],2); // |L| about origin
    }
    for (std::size_t i=recorded.size()*width; i<b.buffers.particles.size(); ++i) near(b.buffers.particles[i],-99);
    for (std::size_t i=recorded.size()*ew; i<b.buffers.energy.size(); ++i) near(b.buffers.energy[i],-88);
    near(b.pos[0].x,0.2*(stop>start ? stop-start : 0));
    near(b.attrs.simTimeElapsed,times.empty() ? elapsed : times.back());
    near(b.KE,0); near(b.PE,0); near(b.mom.norm(),0); near(b.ang_mom.norm(),0);
    assert(checkpoint_exists(folder));
    b.freeMemory();
}
void flush(const std::string& folder)
{
    Ball_group b(1, interactions::linear_vdw);
    setup(b,folder,11,1);
    assert(b.sim_looper(1)); // Steps 1..10; flush at the tenth recording interval.
    near(b.pos[0].x,2);
    near(b.attrs.simTimeElapsed,1);
    assert(b.attrs.num_writes==0);
    assert(std::all_of(b.buffers.particles.begin(),b.buffers.particles.end(),[](double v){return v==0;}));
    assert(std::all_of(b.buffers.energy.begin(),b.buffers.energy.end(),[](double v){return v==0;}));
    std::ifstream data(folder+"/0_simData.csv");
    assert(data.good());
    std::string line;
    int lines=0;
    while (std::getline(data,line)) if (!line.empty()) ++lines;
    assert(lines>=10);
    assert(checkpoint_exists(folder));
    b.freeMemory();
}
void connectivity(const std::string& folder, bool connected)
{
    Ball_group b(2, interactions::linear_vdw);
    setup(b,folder,1,1); // No steps: isolates completion policy from contact forces.
    b.attrs.typeSim=BPCA;
    if (connected) b.pos[1]={1.5,1,0};
    assert(!checkpoint_exists(folder));
    const bool ok=simulation_runner::run(b,1);
    assert(ok==connected);
    assert(b.attrs.isConnectedFails==(connected ? 0 : 3));
    assert(checkpoint_exists(folder)==connected);
    b.freeMemory();
}
}
int main(int argc, char** argv)
{
    model_dispatch();
    assert(argc==2);
    const std::string root=argv[1];
    cadence(root+"/sparse",1,6,2,false,0,{2,4},{0.2,0.4});
    cadence(root+"/resumed",3,6,2,false,1,{4},{1.2});
    cadence(root+"/debug",2,5,2,true,0,{2,3,4},{0.2,0.2,0.4});
    cadence(root+"/empty",1,1,1,false,0,{},{});
    // No interval reached. Legacy must not force the final v2 save.
    {
        Ball_group b(1, interactions::linear_vdw);
        setup(b,root+"/short",3,5);
        assert(simulation_runner::run(b,1));
        assert(b.attrs.num_writes == 0);
        near(b.attrs.simTimeElapsed,0);
        near(b.pos[0].x,0.4);
    }
    {
        Ball_group b(1, interactions::linear_vdw);
        setup(b,root+"/invalid",2,0);
        bool rejected=false;
        try { simulation_runner::run(b,1); }
        catch (const std::invalid_argument&) { rejected=true; }
        assert(rejected && !checkpoint_exists(root+"/invalid"));
        near(b.pos[0].x,0);
    }
    flush(root+"/flush");
    connectivity(root+"/connected",true);
    connectivity(root+"/disconnected",false);
    std::cout << "Simulation runner checks passed.\n";
}
