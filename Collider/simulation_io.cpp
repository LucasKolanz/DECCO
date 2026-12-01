// Extracted from ball_group.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "simulation_io.hpp"
#include "ball_group.hpp"
#include "../utilities/Utils.hpp"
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
        sav_file = state.attrs.output_folder+std::to_string(counter)+"_"+type+"data."+state.attrs.filetype;
    }
    else if (state.attrs.data_type == 1) //csv
    {
        sav_file = state.attrs.output_folder+std::to_string(counter)+"_"+type+"simData.csv";
    }
    else
    {
        std::string message("ERROR: data_type '"+state.attrs.filetype+"' not supported.\n");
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
    out_stream<<",kin:"<<state.attrs.kin<<",kout:"<<state.attrs.kout<<",dt:"<<state.attrs.dt;

    return out_stream.str();
}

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


    state.energyBuffer = std::vector<double> (state.data->getWidth("energy"));
    state.energyBuffer[0] = state.attrs.simTimeElapsed;
    state.energyBuffer[1] = state.PE;
    state.energyBuffer[2] = state.KE;
    state.energyBuffer[3] = state.PE+state.KE;
    state.energyBuffer[4] = state.mom.norm();
    state.energyBuffer[5] = state.ang_mom.norm();
    state.data->Write(state.energyBuffer,"energy");

    // Reinitialize energies for next step:
    state.KE = 0;
    state.PE = 0;
    state.mom = {0, 0, 0};
    state.ang_mom = {0, 0, 0};

    // Send position and rotation to buffer:
    state.ballBuffer = std::vector<double> (state.data->getWidth("simData"));
    pt = 0;
    jump = state.data->getSingleWidth("simData");
    for (int i = 0; i < state.attrs.num_particles; i++)
    {
        state.ballBuffer[pt] = state.pos[i].x;
        state.ballBuffer[pt+1] = state.pos[i].y;
        state.ballBuffer[pt+2] = state.pos[i].z;
        state.ballBuffer[pt+3] = state.w[i].x;
        state.ballBuffer[pt+4] = state.w[i].y;
        state.ballBuffer[pt+5] = state.w[i].z;
        state.ballBuffer[pt+6] = state.w[i].norm();
        state.ballBuffer[pt+7] = state.vel[i].x;
        state.ballBuffer[pt+8] = state.vel[i].y;
        state.ballBuffer[pt+9] = state.vel[i].z;
        state.ballBuffer[pt+10] = state.group[i];
        pt += jump;
    }
    state.data->Write(state.ballBuffer,"simData",1);

    //Initialize ballBuffer and energyBuffer to the size they should be for actual sim
    state.energyBuffer.clear();
    state.ballBuffer.clear();

    state.energyBuffer = std::vector<double> (state.data->getWidth("energy")*bufferlines);
    state.ballBuffer = std::vector<double> (state.data->getWidth("simData")*bufferlines);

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

void simulation_io::parseSimData(Ball_group& state, std::string line)
{
    std::string lineElement;
    // Get number of balls in file
    int count = 54 / state.attrs.properties;
    state.attrs.num_particles = static_cast<int>((static_cast<int>(std::count(line.begin(), line.end(), ',')) + 1)/11);
    if (state.attrs.num_particles > 0)
    {
        count = state.attrs.num_particles;
    }
    if (state.attrs.properties == -1)
    {
        std::cerr<<"WARNING: attrs.properties not set. Setting attrs.properties = 11 by default."<<std::endl;
        state.attrs.properties = 11;
    }
    // int count = std::count(line.begin(), line.end(), ',') / properties + 1;

    state.allocate_group(count);
    if (state.attrs.JKR)
    {
        state.allocate_group_JKR(count);
    }
    std::stringstream chosenLine(line);  // This is the last line of the read file, containing all data
                                         // for all balls at last time step


    // Get position and angular velocity data:
    for (int A = 0; A < state.attrs.num_particles; A++) {
        for (int i = 0; i < 3; i++)  // Position
        {
            std::getline(chosenLine, lineElement, ',');
            state.pos[A][i] = std::stod(lineElement);
        }
        for (int i = 0; i < 3; i++)  // Angular Velocity
        {
            std::getline(chosenLine, lineElement, ',');
            state.w[A][i] = std::stod(lineElement);
        }
        std::getline(chosenLine, lineElement, ',');  // Angular velocity magnitude skipped
        for (int i = 0; i < 3; i++)                  // velocity
        {
            std::getline(chosenLine, lineElement, ',');
            state.vel[A][i] = std::stod(lineElement);
        }
        std::getline(chosenLine,lineElement);
        state.group[A] = std::stod(lineElement);
        for (int i = 0; i < state.attrs.properties - 11; i++)  // We used 11 elements. This skips the rest.
        {
            std::getline(chosenLine, lineElement, ',');
        }
    }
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

std::string simulation_io::getLastLine(const std::string& path, const std::string& filename)
{


    if (auto simDataStream = std::ifstream(path+filename, std::ifstream::in)) {
        MPIsafe_print(std::cerr,"\nParsing last line of data.\n");

        simDataStream.seekg(-1, std::ios_base::end);  // go to
         // spot before the EOF

        bool keepLooping = true;
        bool first_run = true;
        while (keepLooping) {
            char ch = ' ';
            simDataStream.get(ch);  // Get current byte's data

            if (static_cast<int>(simDataStream.tellg()) <=
                1) {                     // If the data was at or before the 0th byte
                simDataStream.seekg(0);  // The first line is the last line
                keepLooping = false;     // So stop there
            } else if (ch == '\n' && not first_run) {     // If the data was a newline
                keepLooping = false;     // Stop at the current position (if we arent on the first character).
            } else {                     // If the data was neither a newline nor at the 0 byte
                simDataStream.seekg(-2, std::ios_base::cur);  // Move to the front of that data, then to
                                                              // the front of the data before it
            }
            first_run = false;
        }
        std::string line;
        std::getline(simDataStream, line);  // Read the current line
        return line;
    } else {

        std::string message("Could not open simData file: "+path+filename+"... Exiting program.\n");
        MPIsafe_print(std::cerr,message);
        MPIsafe_exit(EXIT_FAILURE);
        return "ERROR"; //This shouldn't return but not returning anything is giving a warning
    }
}

void simulation_io::loadSim(Ball_group& state, const std::string& path, const std::string& filename, bool verbose)
{
    std::string file = filename;
    //file we are loading is csv file
    size_t _pos;
    int file_index;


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

    state.calc_helpfuls();

    if (verbose)
    {
        std::string message("Balls: " + std::to_string(state.attrs.num_particles) + '\n' +
                            "Mass: " + dToSci(state.attrs.m_total) + '\n' +
                            "Approximate radius: " + dToSci(state.attrs.initial_radius) + " cm.\n" +
                            "SOC: " + dToSci(state.attrs.soc) + '\n');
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
            state.attrs.kin = retrieved_double;
        }
        else if (data_t == "kout")
        {
            std::istringstream in_stream(intstr);
            double retrieved_double;
            in_stream >> retrieved_double;
            state.attrs.kout = retrieved_double;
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
    if (get_JKR(path))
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
        // energyBuffer = std::vector<double> (data->getWidth("energy")*bufferlines);
        // ballBuffer = std::vector<double> (data->getWidth("simData")*bufferlines);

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
    if (get_JKR(path))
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
        state.energyBuffer = std::vector<double> (state.data->getWidth("energy")*bufferlines);
        state.ballBuffer = std::vector<double> (state.data->getWidth("simData")*bufferlines);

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
    const int start = state.data->getWidth("simData")*state.attrs.num_writes+Ball*state.data->getSingleWidth("simData");
    state.ballBuffer[start] = state.pos[Ball][0];
    state.ballBuffer[start+1] = state.pos[Ball][1];
    state.ballBuffer[start+2] = state.pos[Ball][2];
    state.ballBuffer[start+3] = state.w[Ball][0];
    state.ballBuffer[start+4] = state.w[Ball][1];
    state.ballBuffer[start+5] = state.w[Ball][2];
    state.ballBuffer[start+6] = state.w[Ball].norm();
    state.ballBuffer[start+7] = state.vel[Ball][0];
    state.ballBuffer[start+8] = state.vel[Ball][1];
    state.ballBuffer[start+9] = state.vel[Ball][2];
    state.ballBuffer[start+10] = state.group[Ball];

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
    state.energyBuffer[start] = state.attrs.simTimeElapsed;
    state.energyBuffer[start+1] = state.PE;
    state.energyBuffer[start+2] = state.KE;
    state.energyBuffer[start+3] = state.PE + state.KE;
    state.energyBuffer[start+4] = state.mom.norm();
    state.energyBuffer[start+5] = state.ang_mom.norm();
}
