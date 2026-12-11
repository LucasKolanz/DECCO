#include <iostream>
#include <fstream>
#include <cmath>
#include <limits>
#include <iomanip>
#include <algorithm>
#include <regex>
#include <cstring>
#include <unordered_set>


#include "DECCOData.hpp"
#include "../Collider/ball_group.hpp"
#include "../utilities/vec3.hpp"
#include "../utilities/Utils.hpp"
#include "../utilities/MPI_utilities.hpp"
#include "../utilities/simple_graph.hpp"

#ifdef EXPERIMENTAL_FILESYSTEM
	#include <experimental/filesystem>
	namespace fs = std::experimental::filesystem;
#else
	#include <filesystem>
	namespace fs = std::filesystem;
#endif

std::string trimFilename(const std::string& file)
{

    const auto pos = file.find_last_of('_');
    if (pos == std::string::npos) {
        MPIsafe_print(std::cerr, "ERROR: filename is not of correct format. Filename is '" + file + "'.\n");
        MPIsafe_exit(-1);
    }

    // If the chunk after '_' starts with "RELAX", keep "_RELAX" (exactly),
    // otherwise keep just up to and including the underscore.
    static constexpr char RELAX[] = "RELAX";
    if (file.compare(pos + 1, sizeof(RELAX) - 1, RELAX) == 0) {
        return file.substr(0, pos + 1 + (sizeof(RELAX) - 1));
    }

    return file.substr(0, pos + 1);
}

//Returns the path + filename of the specified index
//If index < 0 (default is -1) then it will return the largest (completed) index for csv
//and returns largest index that passes allConnected for hdf5
//If relax is true, it looks for the relax file instead of the regular file.
//WARNING: this function also deletes unfinished files that cannot be used
//		   as a restart point, making it a bit dangerous to edit.
std::string find_restart_point(std::string path, const int index,bool relax/*=false*/)
{
	std::string simDatacsv;
	std::string datah5;
	std::string relax_string;

	if (relax)
    {
    	simDatacsv = "_RELAXsimData.csv";
	    datah5 = "_RELAXdata.h5";
		relax_string = "RELAX";
    }
    else
    {
	    simDatacsv = "_simData.csv";
	    datah5 = "_data.h5";
		relax_string = "";
    }
	std::string largest_file_name;
	// std::string simDatacsv = "simData.csv";
    // std::string datah5 = "data.h5";
    int csv = -1;
    std::string dataType = data_type_from_input(path);
    if (dataType == "csv")
    {
        csv = 1;
    }
    else if (dataType == "h5" || dataType == "hdf5")
    {
        csv = 0;
    }
    else
    {
        std::string test_file = path+std::to_string(index);
        if (fs::exists(test_file+simDatacsv))
        {
            return test_file + simDatacsv;
        }
        else if (fs::exists(test_file+datah5))
        {
            return test_file + datah5;
        }
        // else if (fs::exists(test_file+"_data.hdf5"))
        // {
        //     return test_file + "_data.hdf5";
        // }
        else
        {
            MPIsafe_print(std::cerr,"ERROR in find_whole_file_name: dataType '"+dataType+"' not recognized.");
            MPIsafe_exit(-1);
        }
    }

    //if index is greater than zero we know if its csv or h5 so just return here
    if (index >= 0)
    {
        if (csv == 1)
        {
            return path + std::to_string(index) + simDatacsv;
        }
        else
        {
            return path + std::to_string(index) + datah5;
        }
    }

    bool empty = false;

    if (getRank() == 0)
    {

	    std::regex pattern;
	    if (csv)
	    {
	    	if (relax){pattern = std::regex(R"((\d+)_RELAXsimData\.csv)");}
	    	else {pattern = std::regex(R"((\d+)_simData\.csv)");}
	    }
	    else
	    {
	    	if (relax){pattern = std::regex(R"((\d+)_RELAXdata\.h5)");}
	    	else {pattern = std::regex(R"((\d+)_data\.h5)");}

	    }

	    // Store (index, filename) pairs
	    std::vector<std::pair<int, std::string>> files;

	    for (const auto& entry : fs::directory_iterator(path)) {
	        if (entry.is_regular_file()) {
	            std::string fname = entry.path().filename().string();
	            std::smatch match;
	            if (std::regex_match(fname, match, pattern)) {
	                int index = std::stoi(match[1].str());
	                files.emplace_back(index, fname);
	            }
	        }
	    }

	    if (files.empty()) {empty = true;}

	    // Sort by index descending
	    std::sort(files.begin(), files.end(),
	              [](auto& a, auto& b) { return a.first > b.first; });



	    // Print results
	    for (auto it = files.begin(); it != files.end(); /* no ++ here */)
	    {
	    	const auto idx  = it->first;
			const auto name = it->second;
			std::string checkpt_file = path+std::to_string(idx)+"_"+relax_string+"checkpoint.txt";

	    	bool checkpoint_exists = fs::exists(checkpt_file);

	    	if (csv == 1 && index < 0 && !checkpoint_exists)
		    {

	            std::string file1 = path + name;
	            std::string file2 = path + name.substr(0,name.size()-simDatacsv.size()) + "_" + relax_string + "constants.csv";
	            std::string file3 = path + name.substr(0,name.size()-simDatacsv.size()) + "_" + relax_string + "energy.csv";

	            std::cerr<<"Removing the following files: \n\t"<<file1<<"\n\t"<<file2<<"\n\t"<<file3<<std::endl;

	            delete_file(file1);
	            delete_file(file2);
	            delete_file(file3);

		        it = files.erase(it);
		    }
			else if (csv == 0 && index < 0 && !checkpoint_exists)
			{
		    	Ball_group temp(idx,/*JKR=*/false);
		    	temp.parse_input_file(path);
		    	temp.loadSim(path,name,/*verbose=*/false);
		        if (!isConnected(temp.pos,temp.R,temp.attrs.num_particles))
		        {
		            std::string file1 = path + name;
	            	std::cerr<<"Removing the following files: \n\t"<<file1<<std::endl;
		            delete_file(file1);
	            	// std::cerr<<"Removing the following files: \n\t"<<checkpt_file<<std::endl;
		            // delete_file(checkpt_file);

		            it = files.erase(it);
				}
				else
				{
					break;
				}
			}
			else
			{
				break;
			}
		}

		if (!files.empty()) {
            largest_file_name = files.front().second;  // pick the new top
        } else {
            largest_file_name = "";
        }
	}

	MPIsafe_bcast_string(largest_file_name, /*root=*/0);

	if (largest_file_name == "")
	{
		return "";
	}
    return path + largest_file_name;
}

//This function returns the name of the file in the directory path with the index index.
//If relax is true, it looks for the relax file instead of the regular file
//It differes from find_whole_file_name because it won't delete anything and you give an index of -1.
std::string find_file_name(std::string path,int index,bool relax/*=false*/)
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
    int file_index;


    for (const auto & entry : fs::directory_iterator(path))
    {

        file = entry.path();
        size_t slash_pos = file.find_last_of("/");
        file = file.erase(0,slash_pos+1);
        size_t _pos = file.find_first_of("_");

        if (_pos != std::string::npos) // only go in here if we found a data file
        {
            //Is the data in csv format? (but first verify the call to substr wont fail)
            if (file.size() >= simDatacsv.size() && file.substr(file.size()-simDatacsv.size(),file.size()) == simDatacsv)
            {
                file_index = stoi(file.substr(0,file.find_first_of("_")));

                if (file_index == index)
                {
                    return path+file;
                }

            }
            else if (file.size() >= datah5.size() && file.substr(file.size()-datah5.size(),file.size()) == datah5)
            {
                file_index = stoi(file.substr(0,file.find_first_of("_")));
                if (file_index == index)
                {
                    return path+file;
                }
            }
        }
    }

    MPIsafe_print(std::cerr,"ERROR: file at path '"+path+"' with index '"+std::to_string(index)+"' not found. Now exiting . . .\n");
    exit(-1);
}

//Deletes the given file. Should give this function a full file path.
void delete_file(const std::string& delete_me)
{
	if (fs::exists(delete_me))
	{
		int status = remove(delete_me.c_str());
		if (status != 0)
	    {
	        MPIsafe_print(std::cerr,"File: '"+delete_me+"' could not be removed, now exiting with failure.\n");
	        MPIsafe_exit(EXIT_FAILURE);
	    }
	}
	else
	{
	    MPIsafe_print(std::cerr,"File: '"+delete_me+"' does not exist. Skipping deletion.\n");
	}
}
