// Real configuration/CSV initialization fixtures; no simulation timesteps.
#include "../Collider/ball_group.hpp"
#include "../utilities/json_io.hpp"
#include "../Collider/simulation_initialization.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>

using nlohmann::json;

namespace {
void near(double actual, double expected)
{
    assert(std::isfinite(actual));
    assert(std::abs(actual-expected)<=1e-12*std::max(1.0,std::abs(expected)));
}
json input_for(json input, const std::string& folder, const std::string& kind)
{
    fs::create_directories(folder);
    // Exercise inheritance through both the constructor and direct initialization.
    for (const char* key : {"density", "OMPthreads", "maxConnectedFails", "lnSigma"})
        input.erase(key);
    input["output_folder"]=folder;
    input["simType"]=kind;
    input["dataFormat"]="csv";
    input["contactModel"]="linearHysteretic"; input["attractionModel"]="vdw"; input["weld"]="false";
    input["radiiDistribution"]="constant";
    input["genBalls"]=2; input["scaleBalls"]=1;
    input["Ha"]=0; input["G"]=0;
    input["u_s"]=0; input["u_r"]=0;
    input["h_min"]=0.1; input["v_custom"]="2";
    input["dt"]=0.125; input["kin"]=8; input["kout"]=4;
    input["steps"]=20; input["skip"]=2;
    return input;
}
void save_input(const json& input, const std::string& folder)
{
    std::ofstream out(folder+"input.json");
    assert(out.good());
    out << input;
}
void write_stage(const std::string& folder, int index)
{
    Ball_group source(2, interactions::linear_vdw);
    source.parse_input_file(folder);
    for (int i=0; i<2; ++i) {
        source.R[i]=source.m[i]=1; source.moi[i]=0.4;
        source.pos[i]={10.0+(index+1)*i,0,0};
        source.vel[i]={0,double(index),0}; source.w[i]={0,0,0};
        source.group[i]=0;
    }
    source.getMass();
    source.sim_init_write(index);
    source.freeMemory();
}
void check_loaded(Ball_group& b, simType kind, bool relaxation)
{
    assert(b.attrs.typeSim==kind && b.attrs.num_particles==2);
    near(b.pos[0].x,-1.5); near(b.pos[1].x,1.5);
    near(b.attrs.m_total,2);
    near(b.attrs.dt,0.125); // Positive configured dt is retained on this path.
    for (int i=0; i<2; ++i) {
        near(b.R[i],1); near(b.m[i],1);
        near(b.vel[i].x,0); near(b.vel[i].y,relaxation ? 0 : 2);
        near(b.vel[i].z,0); near(b.w[i].norm(),0);
        assert(b.group[i]==0);
    }
    b.freeMemory();
}
void loaded_case(const json& defaults, std::string folder,
                 const std::string& name, simType kind, bool direct)
{
    // Two available stages distinguish forwarding index 2 from loading latest 4.
    json input=input_for(defaults,folder,"BPCA");
    save_input(input,folder);
    write_stage(folder,2); write_stage(folder,4);
    input["simType"]=name;
    input["relaxIndex"]=2;
    save_input(input,folder);
    const int constructor_index=kind==relax ? 4 : 2;
    if (direct) {
        Ball_group b;
        b.parse_input_file(folder);
        simulation_initialization::initialize_configured(b,folder,constructor_index);
        check_loaded(b,kind,kind==relax);
    } else {
        Ball_group b(folder,constructor_index);
        check_loaded(b,kind,kind==relax);
    }
    assert(fs::exists(folder+"2_simData.csv") && fs::exists(folder+"4_simData.csv"));
}
void fresh_case(const json& defaults, std::string folder,
                const std::string& name, simType kind)
{
    save_input(input_for(defaults,folder,name),folder);
    Ball_group b(folder); // Default index -1 must select fresh initialization.
    assert(b.attrs.typeSim==kind && b.attrs.num_particles==2 && b.attrs.allocated);
    for (int i=0; i<2; ++i) {
        near(b.R[i],1); assert(b.m[i]>0);
        assert(b.group[i]==0);
        near(b.vel[i].norm(),0);
    }
    assert(std::isfinite(b.attrs.dt) && b.attrs.dt>0);
    assert(b.attrs.steps>0 && b.attrs.skip>0);
    b.freeMemory();
}
void invalid_relax(const json& defaults, std::string folder, int index, bool direct)
{
    json input=input_for(defaults,folder,"relax");
    input["relaxIndex"]=index;
    save_input(input,folder);
    std::ostringstream errors;
    auto* previous=std::cerr.rdbuf(errors.rdbuf());
    auto check=[](const Ball_group& b) {
        assert(b.attrs.typeSim==relax && !b.attrs.allocated);
        assert(b.attrs.num_particles==0 && b.pos==nullptr && b.data==nullptr);
    };
    if (direct) {
        Ball_group b;
        b.parse_input_file(folder);
        simulation_initialization::initialize_configured(b,folder);
        check(b);
    } else {
        Ball_group b(folder);
        check(b);
    }
    std::cerr.rdbuf(previous);
    // Preserve even the legacy wording: zero also reports '< 0'.
    assert(errors.str().find("relax_index is ("+std::to_string(index)+") < 0")!=std::string::npos);
}
}
int main(int argc, char** argv)
{
    assert(argc==3);
    json defaults;
    std::ifstream input(argv[2]); assert(input.good()); input >> defaults;
    const std::string root=std::string(argv[1])+"/";
    const std::string names[]={"BPCA","BCCA","BAPA","relax"};
    const simType kinds[]={BPCA,BCCA,BAPA,relax};
    std::cout << "==============STARTING CONSTRUCTOR DISPATCH TESTS==============\n";
    for (int i=0; i<4; ++i) {
        for (bool direct : {false,true})
            loaded_case(defaults,root+names[i]+std::to_string(direct)+"/",names[i],kinds[i],direct);
        if (i<3) fresh_case(defaults,root+names[i]+"_fresh/",names[i],kinds[i]);
    }
    for (int index : {-1,0})
        for (bool direct : {false,true})
            invalid_relax(defaults,root+"invalid_"+std::to_string(index)+std::to_string(direct)+"/",index,direct);
    std::cout << "Constructor/configured initialization dispatch checks passed.\n";
    std::cout << "==============END CONSTRUCTOR DISPATCH TESTS==============\n\n";
}
