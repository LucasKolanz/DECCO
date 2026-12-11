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
#include "../utilities/vec3.hpp"
#include "../utilities/Utils.hpp"
#include "../utilities/MPI_utilities.hpp"

std::string getDataStringFromIndex(const int data_index)
{
	if (data_index < 0 || data_index > num_data_types-1)
	{
		MPIsafe_print(std::cerr,"DECCOData ERROR: data_index '"+std::to_string(data_index)+"' is out of range.\n");
		return "DECCOData ERROR";
	}
	return data_types[data_index];
}


int getDataIndexFromString(std::string data_type)
{
	for (int i = 0; i < num_data_types; ++i)
	{
		if (data_type == data_types[i])
		{
			return i;
		}
	}
	MPIsafe_print(std::cerr,"DECCOData ERROR: dataType '"+data_type+"' not found in class.\n");
	return -1;
}

void printVec(std::vector<double> v)
{
	if (getRank() == 0)
	{
		int i;
		for (i = 0; i < v.size()-1; i++)
		{
			std::cout<<v[i]<<", ";
		}
		std::cout<<v[i]<<std::endl;
	}
}

DECCOData::~DECCOData(){};
/*
Mandatory class input
	storage_method: either "h5"/"hdf5" for an hdf5 file format or "csv" for a csv format. Will be whatever the file
					extension is in "fname" variable
Optional class input
	num_particles : the number of particles in the DECCO simulation, only needed for a fixed hdf5 storage
	writes        : the number of writes that will happen in the DECCO simulation, only needed for a fixed hdf5 storage
	steps   	  : the number of sims for writing out timing
*/
DECCOData::DECCOData(std::string fname, int num_particles, int writes, int steps) :
	filename(fname),
	num_particles(num_particles),
	writes(writes),
	steps(steps)
{
	//If writes is set we know we want a fixed hdf5 file storage
	if (writes > 0 || steps > 0)
	{
		fixed = true;
	}
	else
	{
		fixed = false;
	}



	int dot_index = filename.find_last_of('.');
	storage_type = filename.substr(dot_index+1,filename.length()-dot_index);
	//Transform storage_type to be not case sensitive
	std::transform(storage_type.begin(), storage_type.end(), storage_type.begin(), ::tolower);
	#ifndef HDF5_ENABLE
		MPIsafe_print(std::cerr,"Not compiled with HDF5. CSV format will be used for data.\n");
		filename = trimFilename(filename);
		csvdata = true;
		h5data = false;
		C = CSVHandler(filename);
		// if (storage_type != "csv")
		// {
		// 	// filename = filename.substr(0,filename.length()-4);
		// }
	#else
		if (storage_type == "h5" || storage_type == "hdf5")
		{
			h5data = true;
			csvdata = false;
			H = HDF5Handler(filename,fixed);
		}
		else if (storage_type == "csv")
		{
			filename = trimFilename(filename);
			csvdata = true;
			h5data = false;
			C = CSVHandler(filename);
			// filename = filename.substr(0,filename.length()-4);
		}
		else
		{
			MPIsafe_print(std::cerr,"DECCOData ERROR: storage_type '"+storage_type+"' not available.\n");
			MPIsafe_exit(-1);
		}
	#endif

	//If user specified number of writes but a storage_type other than hdf5 then default to hdf5 and warn user
	// if (fixed && not h5data)
	// {
	// 	std::cerr<<"DECCOData warning: specified a non-negative number of writes (which indicates a fixed size hdf5 storage) and a storage_type other than hdf5. Defaulting to a fixed size hdf5 storage_type."<<std::endl;
	// }

}



//copy constructor to handle the data handlers
DECCOData& DECCOData::operator=(const DECCOData& rhs)
{
	C=rhs.C;
	#ifdef HDF5_ENABLE
		H=rhs.H;
	#endif
	return *this;
}

//Write the data given with the method specified during class construction
//This includes taking care of headers for csv and metadata for hdf5
//@param data_type is one of "simData", "constants", "energy", "timing",
//@param data is the data to be written. Can only be an std::stringstream
//		(for csv data_type) or std::vector<double> (for hdf5 data_type)
//@returns true if write succeeded, false otherwise
bool DECCOData::Write(std::vector<double> &data, std::string data_type,int add_writes)
{
	bool retVal;
	if (h5data)
	{
		#ifdef HDF5_ENABLE
			retVal = writeH5(data,data_type);
			if (add_writes > 0)
			{
				H.addWrites(add_writes);
			}
		#else
			return 0;
		#endif
	}
	else if (csvdata)
	{
		retVal = writeCSV(data,data_type,filename);
	}
	return retVal;
}


std::string DECCOData::ReadMetaData(int data_index)
{
	//if data_index is less than zero a bad data_type was input and write doesn't happen
	if (data_index < 0)
	{
		return ERR_RET_MET;
	}
	std::string datasetName = getDataStringFromIndex(data_index);
	std::string readMetaData;
	if (h5data)
	{
		#ifdef HDF5_ENABLE
			//Has the HDF5 handler been initiated yet?
			if (!H.isInitialized())
			{
				H = HDF5Handler(filename,fixed);
			}

			readMetaData = H.readMetadataFromDataset(datasetName, "metadata");
		#else
			return "ERROR";
		#endif
	}
	else if (csvdata)
	{
		return "ERROR";
		// //Has the csv handler been initiated yet?
		// if (!C.isInitialized())
		// {
		// 	C = CSVHandler(filename,fixed);
		// }

		// readMetaData = C.readMetadataFromDataset(datasetName);
	}

	return readMetaData;
}

std::string DECCOData::ReadMetaData(std::string data_type)
{
	int data_index = getDataIndexFromString(data_type);
	std::string readMetaData = ReadMetaData(data_index);
	return readMetaData;
}

std::vector<double> DECCOData::Read(std::string data_type, bool all, int line,std::string file)
{
	if (file == "")
	{
		file = filename;
	}


	std::vector<double> data_read;
	if (file.substr(file.size()-3,file.size()) == ".h5")
	{
		#ifdef HDF5_ENABLE
			//Has the HDF5 handler been initiated yet?
			if (!H.isInitialized())
			{
				H = HDF5Handler(file,fixed);
			}

			if (all)
			{
				data_read = H.readFile(data_type, 0, 0);
			}
			else
			{
				int data_index = getDataIndexFromString(data_type);
				int start = 0;
				//if data_index is less than zero a bad data_type was input and write doesn't happen
				if (data_index < 0)
				{
					return data_read;
				}

				if (line < 0)
				{
					start = (writes+line)*widths[data_index];
				}
				else
				{
					start = (line)*widths[data_index];
					// start = line*widths[data_index];
				}

				data_read = H.static_readFile(data_type,start,widths[data_index],false,file);

			}
		#else // csv's are still being read by functions in ball_group
			MPIsafe_print(std::cerr,"ERROR: csv file type not yet readable by DECCOData.\n");
			MPIsafe_exit(-1);
		#endif
		// std::cerr<<data_read<<std::endl;
	}
	else if (file.substr(file.size()-4,file.size()) == ".csv")
	{
		MPIsafe_print(std::cerr,"ERROR: csv file type not yet readable by DECCOData.\n");
		MPIsafe_exit(-1);
	}
	return data_read;
}

void DECCOData::WriteMeta(const std::string& metadata, const std::string& metadataName, \
    			const std::string& datasetName)
{
	#ifdef HDF5_ENABLE
		if (h5data)
		{
    		H.attachSimMetadataToDataset(metadata,metadataName,datasetName);
		}
		else
		{
			MPIsafe_print(std::cerr,"Function WriteMeta only available for h5 ouput data format.\n");
			MPIsafe_exit(-1);
		}
	#else
		MPIsafe_print(std::cerr,"Function WriteMeta only available for h5 ouput data format.\n");
		MPIsafe_exit(-1);
    #endif
}


//This function returns the status of how many writes have happened. It also sets the written_so_far values
//	if there is more than zero and less then max_writes writes.
//@return 0 if there is no writes so far (I don't think this should happen but if it does, more stuff needs to happen).
//@return int >0 for how many writes there have been.
//@return -1 if there are writes and the sim is already finished.
#ifdef HDF5_ENABLE
int DECCOData::setWrittenSoFar(const std::string path, const std::string file)
{
	hsize_t energy_size = H.get_data_length(path+file,"energy");
	int energy_width = getSingleWidth("energy");
	int writes_so_far=H.readWrites(path,file);
	writes = writes_so_far;

	if (writes_so_far*energy_width == energy_size)
	{
		return -1;
	}
	else if (writes_so_far == 0)
	{
		return 0;
	}

	// std::cerr<<writes_so_far<<std::endl;
	for (int i = 0; i < num_data_types; i++)
	{
		written_so_far[i] = writes_so_far*widths[i];
		// std::cerr<<"widths: "<<widths[i]<<std::endl;
		// std::cerr<<"written so far: "<<written_so_far[i]<<std::endl;
	}

	return writes_so_far;
}
#endif

bool DECCOData::deleteData()
{
	bool result = false;
	#ifndef	HDF5_ENABLE
		result = C.deleteData();
	#else
		if (h5data)
		{
			result = H.deleteData();
		}
		else
		{
			result = C.deleteData();
		}
	#endif
	return result;
}


void DECCOData::loadSimData(const std::string path, const std::string file,vec3 *pos,vec3 *w,vec3 *vel,int *group)
{
	std::vector<double> out = Read("simData",false,-1,path+file);
	// printVec(out);

	for (int i = 0; i < num_particles; ++i)
	{
		int out_ind = i*getSingleWidth("simData");
		pos[i].x = out[out_ind];
		pos[i].y = out[out_ind+1];
		pos[i].z = out[out_ind+2];

		w[i].x = out[out_ind+3];
		w[i].y = out[out_ind+4];
		w[i].z = out[out_ind+5];

		vel[i].x = out[out_ind+7];
		vel[i].y = out[out_ind+8];
		vel[i].z = out[out_ind+9];

		group[i] = out[out_ind+10];
	}
}

int DECCOData::getNumTypes()
{
	return num_data_types;
}

int DECCOData::getWidth(std::string data_type)
{
	return widths[getDataIndexFromString(data_type)];
}

int DECCOData::getSingleWidth(std::string data_type)
{
	return single_ball_widths[getDataIndexFromString(data_type)];
}

std::string DECCOData::getFileName()
{
	return filename;
}

bool DECCOData::writeCheckpoint()
{
	std::string checkpt_file;
	if (csvdata)
	{
		checkpt_file = filename+"checkpoint.txt";
	}
	else
	{
		checkpt_file = filename.substr(0,filename.find_last_of('_')+1)+"checkpoint.txt";
	}

	// std::cerr<<"CREATING FILE: "<<checkpt_file<<std::endl;
	std::ofstream output(checkpt_file);
	if (not output.good())
	{
        auto const errNo = errno;
        std::string errMessage = "Failed to create file "+checkpt_file+": "+std::to_string(errNo)+": "+std::strerror(errNo);
        throw std::runtime_error(errMessage);
        return false;
	}
	return true;
}
