/**
 * @file simulation_io.cpp
 * @brief Coordinate particle recording, stage discovery and completion.
 * @ingroup decco_stage_io
 * @see @ref decco_execution_guide
 */
// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "interactions/interaction_dispatch.hpp"
#include "interactions/interaction_initialization.hpp"
#include "simulation_io.hpp"
#include "ball_group.hpp"
#include "simulation_runner.hpp"
#include "simulation_restart.hpp"
#include "../utilities/connectivity.hpp"
#include <regex>
#include <ctime>
#include <stdexcept>
#include <iostream>
#include <cstdlib>
#include <cmath>
#include "../utilities/formatting.hpp"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <vector>

void simulation_io::init_data(Ball_group& state, int counter)
{

    if (state.data != nullptr)
    {
        delete state.data;
        state.data = nullptr;
    }

    std::string type = "";

    if (state.attrs.typeSim == relax)
    {
        type = "RELAX";
    }

    std::string sav_file;
    if (state.attrs.data_type == 0) //h5
    {
        sav_file = state.attrs.output_folder+std::to_string(counter)+"_"+type+"data.h5";
    }
    else if (state.attrs.data_type == 1) //csv
    {
        sav_file = state.attrs.output_folder+std::to_string(counter)+"_"+type+"simData.csv";
    }
    else
    {
        std::string message("ERROR: data_type '"+std::to_string(state.attrs.data_type)+"' not supported.\n");
        MPIsafe_print(std::cerr,message);
        MPIsafe_exit(EXIT_FAILURE);
    }

    if(state.attrs.skip > 0)
    {
        state.data = new DECCOData(sav_file,state.attrs.num_particles,state.attrs.steps/state.attrs.skip+1,state.attrs.steps);
    }
    else
    {
        state.data = new DECCOData(sav_file,state.attrs.num_particles,0,state.attrs.steps);
    }

}

std::string simulation_io::get_data_info(Ball_group& state)
{
    std::ostringstream out_stream;
    out_stream << std::setprecision(std::numeric_limits<double>::max_digits10);

    out_stream<<"steps:"<<state.attrs.steps<<",skip:"<<state.attrs.skip;
    const auto& linear = state.attrs.interactions.linear;
    out_stream << ",kin:" << linear.loading_stiffness
               << ",kout:" << linear.unloading_stiffness << ",dt:" << state.attrs.dt;

    return out_stream.str();
}

namespace {
void pack_particle(const Ball_group& state, int i, double* row)
{
    row[0] = state.pos[i].x;
    row[1] = state.pos[i].y;
    row[2] = state.pos[i].z;
    row[3] = state.w[i].x;
    row[4] = state.w[i].y;
    row[5] = state.w[i].z;
    row[6] = state.w[i].norm();
    row[7] = state.vel[i].x;
    row[8] = state.vel[i].y;
    row[9] = state.vel[i].z;
    row[10] = state.group[i];
}

void pack_energy(const Ball_group& state, double* row)
{
    row[0] = state.attrs.simTimeElapsed;
    row[1] = state.PE;
    row[2] = state.KE;
    row[3] = state.PE+state.KE;
    row[4] = state.mom.norm();
    row[5] = state.ang_mom.norm();
}
} // namespace

void simulation_io::sim_init_write(Ball_group& state, int counter)
{
    MPIsafe_print(std::cerr,"Sim init write for index: " + std::to_string(counter) + '\n');
    state.init_data(counter);

    // if (counter > 0) { filename.insert(0, std::to_string(counter) + '_'); }

    std::vector<double> constData(state.data->getWidth("constants")*state.attrs.num_particles);
    // Write constant data:
    int pt = 0;
    int jump = state.data->getSingleWidth("constants");
    for (int i = 0; i < state.attrs.num_particles; i++)
    {
        constData[pt] = state.R[i];
        constData[pt+1] = state.m[i];
        constData[pt+2] = state.moi[i];
        pt += jump;
    }

    state.data->Write(constData,"constants"); //THIS MUST COME BEFORE THE NEXT WRITE METADATA otherwise the h5 file wont be initiated
    if (state.attrs.data_type == 0) //This meta write is for restarting jobs. Only necessary for hdf5
    {
        state.data->WriteMeta(state.get_data_info(),state.attrs.sim_meta_data_name,"constants");
    }


    state.buffers.energy = std::vector<double> (state.data->getWidth("energy"));
    pack_energy(state, state.buffers.energy.data());
    state.data->Write(state.buffers.energy,"energy");

    // Reinitialize energies for next step:
    state.KE = 0;
    state.PE = 0;
    state.mom = {0, 0, 0};
    state.ang_mom = {0, 0, 0};

    // Send position and rotation to buffer:
    state.buffers.particles = std::vector<double> (state.data->getWidth("simData"));
    pt = 0;
    jump = state.data->getSingleWidth("simData");
    for (int i = 0; i < state.attrs.num_particles; i++)
    {
        pack_particle(state, i, state.buffers.particles.data()+pt);
        pt += jump;
    }
    state.data->Write(state.buffers.particles,"simData",1);

    //Initialize buffers.particles and buffers.energy to the size they should be for actual sim
    state.buffers.energy.clear();
    state.buffers.particles.clear();

    state.buffers.energy = std::vector<double> (state.data->getWidth("energy")*bufferlines);
    state.buffers.particles = std::vector<double> (state.data->getWidth("simData")*bufferlines);

    //initialize num_writes
    state.attrs.num_writes = 0;

    std::cerr << "\nSimulating " << state.attrs.steps * state.attrs.dt / 60 / 60 << " hours.\n";
    std::cerr << "Total mass: " << state.attrs.m_total << '\n';
    std::cerr << "\n===============================================================\n";


    //test writing out the angular position
    // std::ofstream outfile;
    // outfile.open("/mnt/49f170a6-c9bd-4bab-8e52-05b43b248577/SpaceLab_branch/SpaceLab_data/jobs/JKRTest/angularPosition.txt", std::ios_base::app);

    // for (int i = 0; i < attrs.num_particles; ++i)
    // {
    //     outfile<<scientific(Eu0[i])<<','<<scientific(Eu[i])<<";";
    // }
    // outfile<<'\n';

}


void simulation_io::loadConsts(Ball_group& state, const std::string& path, const std::string& filename)
{
    // Get radius, mass, moi:
    std::string constantsFilename = path + filename;// + "constants.csv";
    if (auto ConstStream = std::ifstream(constantsFilename, std::ifstream::in)) {
        std::string line, lineElement;
        for (int A = 0; A < state.attrs.num_particles; A++) {
            std::getline(ConstStream, line);  // Ball line.
            std::stringstream chosenLine(line);
            std::getline(chosenLine, lineElement, ',');  // Radius.
            state.R[A] = std::stod(lineElement);
            std::getline(chosenLine, lineElement, ',');  // Mass.
            state.m[A] = std::stod(lineElement);
            std::getline(chosenLine, lineElement, ',');  // Moment of inertia.
            state.moi[A] = std::stod(lineElement);
        }
    } else {
        MPIsafe_print(std::cerr,"Could not open constants file: " + constantsFilename + " ... Exiting program.\n");
        MPIsafe_exit(EXIT_FAILURE);
    }
    state.getMass();
}


void simulation_io::loadSim(Ball_group& state, const std::string& path, const std::string& filename, bool verbose)
{
    std::string file = filename;
    //file we are loading is csv file
    size_t _pos;
    int file_index;


    if (state.attrs.v2 || simulation_io::is_v2(path+file)) {
        simulation_io::load_snapshot(state,path+file);
        return;
    }
    if (file.substr(file.size()-4,file.size()) == ".csv")
    {
        state.loadDatafromCSV(path,file);
    }
    else if (file.substr(file.size()-3,file.size()) == ".h5")
    {
        #ifdef HDF5_ENABLE
            state.loadDatafromH5(path,file);
        #else
            MPIsafe_print(std::cerr,"ERROR: HDF5 not enabled, could not open file '"+path+file+"'. Please recompile with -DHDF5_ENABLE and try again.\n");
            MPIsafe_exit(EXIT_FAILURE);
        #endif
    }
    else
    {
        MPIsafe_print(std::cerr,"ERROR: filename in loadSim is of unknown type.\n");
        MPIsafe_exit(EXIT_FAILURE);
    }

    interactions::initialize_existing(state);
    state.calc_helpfuls();

    if (verbose)
    {
        std::string message("Balls: " + std::to_string(state.attrs.num_particles) + '\n' +
                            "Mass: " + formatting::scientific(state.attrs.m_total, 6) + '\n' +
                            "Approximate radius: " + formatting::scientific(state.attrs.initial_radius, 6) + " cm.\n" +
                            "SOC: " + formatting::scientific(state.attrs.soc, 6) + '\n');
        MPIsafe_print(std::cerr,message);
    }

    if (state.attrs.weld)
    {
        state.set_num_groups();
        state.allocate_weld_group(state.attrs.num_groups);
    }
}

void simulation_io::parse_meta_data(Ball_group& state, std::string metadata)
{
    std::string subdata,data_t,intstr;
    size_t comma_pos,colon_pos;
    bool run = true;

    while (run)
    {
        comma_pos = metadata.find_first_of(",");
        subdata = metadata.substr(0,comma_pos);
        colon_pos = subdata.find_first_of(":");

        data_t = subdata.substr(0,colon_pos);
        intstr = subdata.substr(colon_pos+1,subdata.length());

        if (data_t == "steps")
        {
            state.attrs.steps = stoi(intstr);
        }
        else if (data_t == "skip")
        {
            state.attrs.skip = stoi(intstr);
        }
        else if (data_t == "kin")
        {
            std::istringstream in_stream(intstr);
            double retrieved_double;
            in_stream >> retrieved_double;
            state.attrs.interactions.linear.loading_stiffness = retrieved_double;
        }
        else if (data_t == "kout")
        {
            std::istringstream in_stream(intstr);
            double retrieved_double;
            in_stream >> retrieved_double;
            state.attrs.interactions.linear.unloading_stiffness = retrieved_double;
        }
        else if (data_t == "dt")
        {
            std::istringstream in_stream(intstr);
            double retrieved_double;
            in_stream >> retrieved_double;
            state.attrs.dt = retrieved_double;
        }
        else
        {
            MPIsafe_print(std::cerr,"DECCO ERROR: sim metadata '"+data_t+"' doesn't exist.\n");
            exit(EXIT_FAILURE);
        }


        metadata = metadata.substr(comma_pos+1,metadata.length());

        if (comma_pos == std::string::npos)
        {
            run = false;
        }
    }

}

void simulation_io::loadDatafromCSV(Ball_group& state, std::string path, std::string file)
{
    //read metadata to determine steps and skip variables
    std::string meta = "";//CSVHandler::readMetadataFromDataset("constants",path+file,attrs.sim_meta_data_name);
    size_t _pos = file.find_first_of("_");
    int file_index = stoi(file.substr(0,_pos));
    //Need to make metadata for csv before we can read it
    bool has_meta = false;
    //If this error happens then then we cannot restart from midway through a sim.
    //This is because the metadata containing the info needed was missing for somereason

    //CSV cannot restart from midway through a sim at the moment.
    //At the moment this code is copied from loadDatafromH5
    // if (meta == ERR_RET_MET)
    if (false)
    {
        // has_meta = false;
        // //If the highest sim is not finished, we need to load up the previous one and delete the partially completed sim
        // if (!HDF5Handler::sim_finished(path,file))
        // {
        //     std::string rmfile = file;

        //     #ifdef MPI_ENABLE
        //         MPI_Barrier(MPI_COMM_WORLD);

        //         int status;
        //         int send_result;
        //         //If multiple nodes, we don't want to delete until everyone has loaded
        //         if (getRank() == 0)
        //         {
        //             status = remove(rmfile.c_str());
        //             if (getSize() > 1)
        //             {
        //                 for (int i = 1; i < getSize(); i++)
        //                 {
        //                     send_result = MPI_Send(&status, 1, MPI_INT, i, 0, MPI_COMM_WORLD);
        //                     if (send_result != MPI_SUCCESS)
        //                     {
        //                         std::cerr<<"ERROR: MPI_Send to node "<<i<<" errored with code "<<send_result<<std::endl;
        //                         MPIsafe_exit(-1);
        //                     }
        //                 }

        //             }
        //         }
        //         else
        //         {
        //             MPI_Status mpistat;
        //             MPI_Recv(&status, 1, MPI_INT, 0, 0, MPI_COMM_WORLD, &mpistat);
        //             //verify Recv worked
        //             if (mpistat.MPI_ERROR != MPI_SUCCESS)
        //             {
        //                 std::cerr<<"ERROR: MPI_Recv for node "<<getRank()<<" errored with code "<<mpistat.MPI_ERROR<<std::endl;
        //                 MPIsafe_exit(-1);
        //             }
        //         }
        //     #else
        //         int status = remove(rmfile.c_str());
        //     #endif


        //     if (status != 0)
        //     {
        //         std::string message("File: '"+rmfile+"' could not be removed, now exiting with failure.\n");
        //         MPIsafe_print(std::cerr,message);
        //         MPIsafe_exit(EXIT_FAILURE);
        //     }
        //     file_index--;
        //     file = std::to_string(file_index) + file.substr(_pos,file.size());

        // }
    }

    //This needs to be here because its used in the following function
    state.attrs.start_index = file_index;

    int num_particles = CSVHandler::get_num_particles(path,file);
    state.attrs.num_groups = CSVHandler::get_num_groups(path,file);
    state.allocate_group(num_particles);
    if (get_interaction_models(path).uses_wada())
    {
        state.allocate_group_JKR(num_particles);
    }

    //Load constants because this can be done without an initialized instance of DECCOData
    CSVHandler::loadConsts(path,file,state.R,state.m,state.moi);
    state.getMass();


    int writes;
    // if (attrs.typeSim != relax && has_meta) //Relax jobs should not read in the metadata for dt, steps, etc. That is for restarting jobs.
    if (false) //Relax jobs should not read in the metadata for dt, steps, etc. That is for restarting jobs.
    {
        state.parse_meta_data(meta);

        //Now we have all info we need to initialze an instance of DECCOData.
        //However, data_written_so_far needs to be determined and set since this is a restart.
        //All this happens in the next two functions.
        state.init_data(state.attrs.start_index);
        //writes is 0 if there is no writes so far (I don't think this should happen but if it does, more stuff needs to happen).
        //writes is >0 then that is how many writes there have been.
        //writes is -1 if there are writes and the sim is already finished.
        #ifdef HDF5_ENABLE
            writes = state.data->setWrittenSoFar(path,file);
        #endif
    }
    else
    {
        // init_data(attrs.start_index);
        writes = -1;
    }
    // if (writes == 0)//This should really never happen. If it did then there is an empty h5 file
    // {
    //     std::cerr<<"not implimented"<<std::endl;
    //     exit(-1);
    // }
    if(writes > 0) //Works
    {
        //SHOULD NOT RUN UNTIL MID SIM RESTART FOR CSV IS FIGURED OUT
        MPIsafe_print(std::cerr,"ERROR: mid sim restart not initialized for csv files yet.\n");
        MPIsafe_exit(-1);

        // //This cannot be done without an instance of DECCOData, that is why these are different than loadConsts
        // data -> loadSimData(path,file,pos,w,vel);


        // //initiate buffers since we won't call sim_init_write on a restart
        // buffers.energy = std::vector<double> (data->getWidth("energy")*bufferlines);
        // buffers.particles = std::vector<double> (data->getWidth("simData")*bufferlines);

        // MPIsafe_print(std::cerr,"mid_sim_restart\n");
        // attrs.mid_sim_restart = true;
        // attrs.start_step = attrs.skip*(writes-1)+1;
        // attrs.start_index++;
    }
    else if(writes == -1) //Works
    {
        if (state.attrs.typeSim != relax && has_meta)
        {
            state.data -> loadSimData(path,file,state.pos,state.w,state.vel,state.group);
        }
        else
        {
            CSVHandler::loadCSVSimData(path,file,state.pos,state.w,state.vel,state.group);
        }
        state.attrs.start_index++;
    }
    else
    {
        MPIsafe_print(std::cerr,"ERROR: in setWrittenSoFar() output of value '"+std::to_string(writes)+"'.\n");
        MPIsafe_exit(EXIT_FAILURE);
    }


}

#ifdef HDF5_ENABLE
void simulation_io::loadDatafromH5(Ball_group& state, std::string path, std::string file)
{
    //read metadata to determine steps and skip variables
    std::string meta = HDF5Handler::readMetadataFromDataset("constants",path+file,state.attrs.sim_meta_data_name);
    size_t _pos = file.find_first_of("_");
    int file_index = stoi(file.substr(0,_pos));
    bool has_meta = true;
    //If this error happens then then we cannot restart from midway through a sim.
    //This is because the metadata containing the info needed was missing for somereason

    //This needs to be here because its used in the following function
    state.attrs.start_index = file_index;

    int num_particles = HDF5Handler::get_num_particles(path,file);
    state.attrs.num_groups = HDF5Handler::get_num_groups(path,file);
    state.allocate_group(num_particles);
    if (get_interaction_models(path).uses_wada())
    {
        state.allocate_group_JKR(num_particles);
    }

    //Load constants because this can be done without an initialized instance of DECCOData
    HDF5Handler::loadConsts(path,file,state.R,state.m,state.moi);
    state.getMass();

    int writes;
    if (state.attrs.typeSim != relax && has_meta) //Relax jobs should not read in the metadata for dt, steps, etc. That is for restarting jobs.
    {
        state.parse_meta_data(meta);

        //Now we have all info we need to initialze an instance of DECCOData.
        //However, data_written_so_far needs to be determined and set since this is a restart.
        //All this happens in the next two functions.
        state.init_data(state.attrs.start_index);
        //writes is 0 if there is no writes so far (I don't think this should happen but if it does, more stuff needs to happen).
        //writes is >0 then that is how many writes there have been.
        //writes is -1 if there are writes and the sim is already finished.
        writes = state.data->setWrittenSoFar(path,file);
    }
    else
    {

        // init_data(attrs.start_index);
        writes = -1;
    }
    // if (writes == 0)//This should really never happen. If it did then there is an empty h5 file
    // {
    //     std::cerr<<"not implimented"<<std::endl;
    //     exit(-1);
    // }
    if(writes > 0) //Works
    {
        //This cannot be done without an instance of DECCOData, that is why these are different than loadConsts
        state.data -> loadSimData(path,file,state.pos,state.w,state.vel,state.group);


        //initiate buffers since we won't call sim_init_write on a restart
        state.buffers.energy = std::vector<double> (state.data->getWidth("energy")*bufferlines);
        state.buffers.particles = std::vector<double> (state.data->getWidth("simData")*bufferlines);

        MPIsafe_print(std::cerr,"mid_sim_restart\n");
        state.attrs.mid_sim_restart = true;
        state.attrs.start_step = state.attrs.skip*(writes-1)+1;
        // attrs.start_index++;
    }
    else if(writes == -1) //Works
    {
        if (state.attrs.typeSim != relax && has_meta)
        {
            state.data -> loadSimData(path,file,state.pos,state.w,state.vel,state.group);
        }
        else
        {
            HDF5Handler::loadh5SimData(path,file,state.pos,state.w,state.vel,state.group);
        }
        state.attrs.start_index++;
    }
    else
    {
        MPIsafe_print(std::cerr,"ERROR: in setWrittenSoFar() output of value '"+std::to_string(writes)+"'.\n");
        MPIsafe_exit(EXIT_FAILURE);
    }

}
#endif

int simulation_io::check_restart(std::string folder, bool relax)
{
    std::string simDatacsv;
    std::string datah5;

    if (relax)
    {
        simDatacsv = "_RELAXsimData.csv";
        datah5 = "_RELAXdata.h5";
    }
    else
    {
        simDatacsv = "_simData.csv";
        datah5 = "_data.h5";
    }

    std::string file;
    // int tot_count = 0;
    // int file_count = 0;
    int largest_file_index = -1;
    int file_index=0;
    for (const auto & entry : fs::directory_iterator(folder))
    {
        if (!fs::is_regular_file(entry.path())) {
            continue;  // Skip directories or non-regular files
        }

        file = entry.path().filename().string();

        if (file.substr(0,file.size()-4) == "timing")
        {
            return 2;
        }

        //Is the data in csv format? (and isnt job_data.csv)
        if (file.size() >= simDatacsv.size() && file.substr(file.size()-simDatacsv.size(),file.size()) == simDatacsv)
        {
            // file_count++;
            size_t _pos = file.find_first_of("_");
            size_t _secpos = file.substr(_pos+1,file.size()).find_first_of("_");
            _secpos += _pos+1; //add 1 to account for _pos+1 in substr above
            file_index = stoi(file.substr(0,file.find_first_of("_")));

            if (file_index > largest_file_index)
            {
                largest_file_index = file_index;
            }
        }
        else if (file.size() >= datah5.size() && file.substr(file.size()-datah5.size(),file.size()) == datah5)
        {
            size_t _pos = file.find_first_of("_");
            file_index = stoi(file.substr(0,file.find_first_of("_")));
            if (file_index > largest_file_index)
            {
                largest_file_index = file_index;
            }
        }
    }

    if (largest_file_index > -1)
    {
        return 1;
    }
    else
    {
        return 0;
    }


}

void simulation_io::record_particle(Ball_group& state, int Ball)
{
    // Send positions and rotations to buffer:
    if (!state.attrs.v2) {
        const int start = state.data->getWidth("simData")*state.attrs.num_writes+Ball*state.data->getSingleWidth("simData");
        pack_particle(state, Ball, state.buffers.particles.data()+start);
    }

    state.KE += .5 * state.m[Ball] * state.vel[Ball].normsquared() +
            .5 * state.moi[Ball] * state.w[Ball].normsquared();  // Now includes rotational kinetic energy.
    state.mom += state.m[Ball] * state.vel[Ball];
    state.ang_mom += state.m[Ball] * state.pos[Ball].cross(state.vel[Ball]) + state.moi[Ball] * state.w[Ball];
}

void simulation_io::record_particles(Ball_group& state)
{
    for (int Ball = 0; Ball < state.attrs.num_particles; ++Ball)
    {
        record_particle(state, Ball);
    }
}

void simulation_io::record_energy(Ball_group& state)
{
    const int start = state.data->getWidth("energy") * (state.attrs.num_writes - 1);
    pack_energy(state, state.buffers.energy.data()+start);
}

namespace simulation_io {
using namespace decco::io;
std::string prefix(const std::string& path)
{
    auto suffix = fs::path(path).extension() == ".csv" ? "trajectory.csv" : "data.h5";
    return path.substr(0, path.size()-std::string(suffix).size());
}

namespace {
Layout stage_layout(const Ball_group& state)
{
    const auto& a = state.attrs;
    return {a.data_type == 1 ? Format::csv : Format::hdf5, Schema::v2,
            static_cast<std::size_t>(a.num_particles)};
}
}

bool is_v2(const std::string& path)
{
    return detect_schema(path) == Schema::v2;
}

std::string find_stage(const std::string& folder, int index, bool relaxation)
{
    static const std::regex pattern(R"(^(\d+)_(RELAX)?(trajectory\.csv|simData\.csv|data\.h5)$)");
    int best = -1;
    std::string result;
    bool ambiguous = false;
    for (const auto& entry : fs::directory_iterator(folder)) {
        const auto name = entry.path().filename().string();
        std::smatch match;
        if (!std::regex_match(name, match, pattern) || match[2].matched != relaxation) continue;
        const int n = std::stoi(match[1].str());
        if ((index >= 0 && n != index) || n < best) continue;
        ambiguous = n == best;
        best = n;
        result = entry.path().string();
    }
    if (ambiguous) throw std::runtime_error("Multiple trajectories for stage " + std::to_string(best));
    return result;
}

void load_snapshot(Ball_group& state, const std::string& path)
{
    auto reader = open_trajectory(path);
    const auto constants = reader->read_constants();
    const auto frame = reader->read_last_frame();
    const int n = static_cast<int>(constants.size());
    state.allocate_group(n);
    int groups = 1;
    for (int i = 0; i < n; ++i) {
        const auto& c = constants[i];
        const auto& p = frame.particles[i];
        state.R[i] = c.radius;
        state.m[i] = c.mass;
        state.moi[i] = c.moment_of_inertia;
        state.group[i] = p.group_id;
        if (state.attrs.weld && (p.group_id < 0 || p.group_id >= n))
            throw std::runtime_error("Invalid welded group index");
        if (p.group_id >= 0 && p.group_id < n) groups = std::max(groups,p.group_id+1);
        auto vector = [](const Vector3& v) { return vec3(v[0],v[1],v[2]); };
        state.pos[i] = vector(p.position);
        state.vel[i] = vector(p.velocity);
        state.w[i] = vector(p.angular_velocity);
    }
    state.attrs.num_groups = groups;
    state.attrs.num_particles_added = n;
    state.attrs.start_index = n;
    interactions::initialize_existing(state);
    if (state.attrs.weld) state.allocate_weld_group(groups);
    state.calc_helpfuls();
}

#ifndef GPU_ENABLE
namespace {
template<class Action> void on_root(Action action)
{
    std::string message;
    if (!getRank()) {
        try { action(); }
        catch (const std::exception& ex) { message = ex.what(); }
        catch (...) { message = "Stage I/O failed"; }
    }
    MPIsafe_bcast_string(message,0);
    if (!message.empty()) throw std::runtime_error(message);
}

} // namespace

std::string output(const Ball_group& state)
{
    const auto& a = state.attrs;
    const auto name = trajectory_name(stage_layout(state), a.typeSim == relax);
    return (fs::path(a.output_folder)/name).string();
}

namespace {
void flush(Ball_group& s)
{
    s.data->Write(s.buffers.particles,"simData",bufferlines);
    s.buffers.particles.assign(s.data->getWidth("simData")*bufferlines, 0.);
    s.data->Write(s.buffers.energy,"energy");
    s.buffers.energy.assign(s.data->getWidth("energy")*bufferlines, 0.);
    s.attrs.num_writes = 0;
}

void record_legacy(Ball_group& s, unsigned long long current)
{
    if (s.attrs.world_rank != 0) return;
    simulation_io::record_energy(s);
    if (current / s.attrs.skip % 10 == 0) {
        std::cerr << "vMax = " << s.getVelMax() << "\nSteps recorded: " << current/s.attrs.skip
                  << "\nData Write to " << s.data->getFileName() << "\n";
        flush(s);
    }
}

} // namespace

void record_frame(Ball_group& s, unsigned long long current, Output output,
                  simulation_restart::FrameBuffer& buffer)
{
    if (output == Output::v2) {
        const decco::io::Energy energy{s.PE, s.KE, s.PE+s.KE, s.mom.norm(), s.ang_mom.norm()};
        buffer.record(s, current, energy);
        s.attrs.num_writes = 0;
    } else {
        record_legacy(s, current);
    }
    s.KE = s.PE = 0;
    s.mom = s.ang_mom = vec3{};
}

std::unique_ptr<Writer> resume_stage(Ball_group& s, const std::string& path, bool completed)
{
    auto writer = simulation_restart::resume(s, path, completed);
    if (output(s) != path)
        throw std::runtime_error("Restart does not match stage name");
    return writer;
}

namespace {
std::unique_ptr<Writer> open_stage(Ball_group& s, const std::string& path)
{
    const auto base = prefix(path);
    std::unique_ptr<Writer> writer;
    on_root([&] {
        if (fs::exists(base+"checkpoint.txt") || fs::exists(base+"restart.csv"))
            throw std::runtime_error("Stage already exists: " + base);
        writer = create_trajectory(path, stage_layout(s));
    });
    return writer;
}

void reject_stage(const std::string& path, bool csv)
{
    const auto base = prefix(path);
    // Keep rejected results outside discovery and make the stage name reusable.
    on_root([&] {
        int attempt = 1;
        std::string dest;
        do { dest = base+"rejected_"+std::to_string(attempt++); } while (fs::exists(dest));
        fs::create_directory(dest);
        auto move = [&](const std::string& src) {
            fs::rename(src,fs::path(dest)/fs::path(src).filename());
        };
        move(path);
        if (csv) { move(base+"particles.csv"); move(base+"energy.csv"); }
        move(base+"restart.csv");
    });
}

void complete_stage(const std::string& base)
{
    on_root([&] {
        std::ofstream marker;
        marker.exceptions(std::ios::badbit | std::ios::failbit);
        marker.open(base+"checkpoint.txt");
        marker.close();
    });
}
} // namespace

bool run_stage(Ball_group& s, std::unique_ptr<Writer> writer)
{
    return interactions::dispatch(s.attrs.interactions.models, [&](auto physics) {
        return run_stage(physics, s, std::move(writer));
    });
}

template<class Physics>
bool run_stage(Physics physics, Ball_group& s, std::unique_ptr<Writer> writer)
{
    auto& a = s.attrs;
    const auto path = output(s);
    const auto base = prefix(path);
    if (!a.steps || !a.skip || a.skip == std::numeric_limits<Step>::max() ||
        !(a.dt > 0) || !std::isfinite(a.dt))
        throw std::runtime_error("Invalid integration schedule");
    if (!a.mid_sim_restart) {
        a.start_step = 1;
        writer = open_stage(s, path);
    }
    simulation_runner::run_v2(physics, s, writer.get());
    writer.reset();
    a.mid_sim_restart = false;
    if (s.isAggregation() && !connectivity::is_connected(s.pos,s.R,a.num_particles)) {
        reject_stage(path, a.data_type == 1);
        return false;
    }
    complete_stage(base);
    a.isConnectedFails = 0;
    return true;
}

template bool run_stage(interactions::LinearVdw, Ball_group&, std::unique_ptr<Writer>);
template bool run_stage(interactions::LinearNone, Ball_group&, std::unique_ptr<Writer>);
template bool run_stage(interactions::Wada, Ball_group&, std::unique_ptr<Writer>);
#endif
} // namespace simulation_io
