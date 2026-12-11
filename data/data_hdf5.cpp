#ifdef HDF5_ENABLE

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

#ifdef EXPERIMENTAL_FILESYSTEM
	#include <experimental/filesystem>
	namespace fs = std::experimental::filesystem;
#else
	#include <filesystem>
	namespace fs = std::filesystem;
#endif

HDF5Handler::HDF5Handler()=default;
HDF5Handler::~HDF5Handler(){};
HDF5Handler::HDF5Handler(std::string filename,bool fixed=false) : filename(filename),fixed(fixed)
{
	initialized = true;
}

//Make start a class variable so you dont need to keep track
void HDF5Handler::createAppendFile(std::vector<double>& data,const std::string datasetName,size_t start=0,hsize_t maxdim=0) {
    // H5::H5File file;
    // H5::DataSet dataset;
    // H5::DataSpace dataspace;

    if(fs::exists(filename)) {
    	if (datasetExists(filename,datasetName))
    	{
    		// if (fixed)
    		// 	appendDataSet(data,datasetName,start,);
    		// else
    			appendDataSet(data,datasetName,start);

    	}
    	else
    	{
    		createDataSet(data,datasetName,1,maxdim);
    	}
    } else {
        createDataSet(data,datasetName,0,maxdim);
    }
}

//@params datasetName is the name of the dataset you want to read
//@params offset specifies where to start reading in the dataset.
//			If this value is negative, the offset is applied from the
//			end of the dataset.
//@param len specifies the length of data to read starting from the offset.
//@returns the data requested as a 1d vector of doubles. If the returned vector
//			is empty, then the read failed, or you specified len=0.
// If you specify a length longer than the dataset, or an offset further away
// from zero then the length of the dataset, the whole dataset is returned.
std::vector<double> HDF5Handler::readFile(const std::string datasetName, hsize_t start=0, hsize_t len=0) {
    std::vector<double> data;
    if (fs::exists(filename)) {
        H5::H5File file(filename, H5F_ACC_RDONLY);
        H5::DataSet dataset = file.openDataSet(datasetName);
        H5::DataSpace dataspace = dataset.getSpace();

        hsize_t dims_out[1];
        dataspace.getSimpleExtentDims(dims_out, NULL);
        hsize_t total_size = dims_out[0];

        if (start > total_size)
        {
        	MPIsafe_print(std::cerr, "DECCOData ERROR: invalid start input\n");
        	return data;
        }


        if (len > total_size-start || len == 0)
        {
        	len = total_size-start;
        }

        data.resize(len);

        // std::cerr<<"START: "<<start<<std::endl;
        // std::cerr<<"LEN: "<<len<<std::endl;
        // std::cerr<<"data.size(): "<<data.size()<<std::endl;
        // std::cerr<<"total_size: "<<total_size<<std::endl;
        // //start should be
        // //len should be 3

        hsize_t offset[1] = {start};
        hsize_t count[1] = {len};
        dataspace.selectHyperslab(H5S_SELECT_SET, count, offset);

        hsize_t dimsm[1] = {len};              /* memory space dimensions */
	        H5::DataSpace memspace(1, dimsm);

        dataset.read(&data[0], H5::PredType::NATIVE_DOUBLE,memspace,dataspace);

        dataspace.close();
        memspace.close();
	    dataset.close();
	    file.close();
    } else {
    	MPIsafe_print(std::cerr,"File '" + filename + "' does not exist.\n");
    }

    return data;
}

//@params datasetName is the name of the dataset you want to read
//@params offset specifies where to start reading in the dataset.
//			If this value is negative, the offset is applied from the
//			end of the dataset.
//@param len specifies the length of data to read starting from the offset.
//@param file is the .h5 file you want to read
//@returns the data requested as a 1d vector of doubles. If the returned vector
//			is empty, then the read failed, or you specified len=0.
// If you specify a length longer than the dataset, or an offset further away
// from zero then the length of the dataset, the whole dataset is returned.
std::vector<double> HDF5Handler::static_readFile(const std::string datasetName, hsize_t start, hsize_t len,bool neg_offset,std::string readfile)
{
    std::vector<double> data;
    if (fs::exists(readfile)) {
        H5::H5File file(readfile, H5F_ACC_RDONLY);
        H5::DataSet dataset = file.openDataSet(datasetName);
        H5::DataSpace dataspace = dataset.getSpace();

        hsize_t dims_out[1];
        dataspace.getSimpleExtentDims(dims_out, NULL);
        hsize_t total_size = dims_out[0];


        if (start > total_size)
        {
        	MPIsafe_print(std::cerr,"DECCOData ERROR: invalid start input\n");
        	return data;
        }

        if (neg_offset)
        {
        	start = total_size - start;
        }

        if (len > total_size-start || len == 0)
        {
        	len = total_size-start;
        }

        data.resize(len);

        // std::cerr<<"START: "<<start<<std::endl;
        // std::cerr<<"LEN: "<<len<<std::endl;
        // std::cerr<<"data.size(): "<<data.size()<<std::endl;
        // std::cerr<<"total_size: "<<total_size<<std::endl;
        // //start should be
        // //len should be 3

        hsize_t offset[1] = {start};
        hsize_t count[1] = {len};
        dataspace.selectHyperslab(H5S_SELECT_SET, count, offset);

        hsize_t dimsm[1] = {len};              /* memory space dimensions */
	        H5::DataSpace memspace(1, dimsm);

        dataset.read(&data[0], H5::PredType::NATIVE_DOUBLE,memspace,dataspace);

        dataspace.close();
        memspace.close();
	    dataset.close();
	    file.close();
    } else {
    	MPIsafe_print(std::cerr,"File '" + readfile + "' does not exist.\n");
    }

    return data;
}

void HDF5Handler::loadh5SimData(const std::string path, const std::string file,vec3 *pos,vec3 *w,vec3 *vel,int *group)
{
	int n_particles = get_num_particles(path,file);
	int single_ball_width = single_ball_widths[getDataIndexFromString("simData")];
	int width = n_particles*single_ball_width;
	std::vector<double> out = static_readFile("simData",width,0,true,path+file); // get last line
	// printVec(out);

	for (int i = 0; i < n_particles; ++i)
	{
		int out_ind = i*single_ball_width;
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

hsize_t HDF5Handler::get_data_length(std::string readfile,std::string datasetName)
{
	hsize_t total_size;
	if (fs::exists(readfile)) {
        H5::H5File file(readfile, H5F_ACC_RDONLY);
        H5::DataSet dataset = file.openDataSet(datasetName);
        H5::DataSpace dataspace = dataset.getSpace();

        hsize_t dims_out[1];
        dataspace.getSimpleExtentDims(dims_out, NULL);
        total_size = dims_out[0];
    } else {
    	MPIsafe_print(std::cerr,"File '" + readfile + "' does not exist.\n");
    }
    return total_size;
}

int HDF5Handler::readWrites(const std::string path, const std::string f)
{
	std::string file_read = path + f;
	// std::cerr<<"readWrites file: "<<file_read<<std::endl;
	const std::string datasetName("writes");
    H5::H5File file;
    H5::DataSet dataset;
    int value = 0; // uninitialized value

    if(fs::exists(file_read)) {
        file = H5::H5File(file_read, H5F_ACC_RDWR);
    } else {
    	MPIsafe_print(std::cerr,"File " + file_read + " doesn't exist.\n");
        MPIsafe_exit(-1);
    }

    if (datasetExists(file_read,"writes"))
    {

        // Attempt to open the dataset
        dataset = file.openDataSet(datasetName);

        // Read the current value
        dataset.read(&value, H5::PredType::NATIVE_INT);
        // std::cerr<<"value in readWrites"
    }
    else
    {
        // If the dataset doesn't exist, it hasn't been written to yet
        value = 0;
    }

    // Write the (incremented or default) value back to the dataset
    // dataset.write(&value, H5::PredType::NATIVE_INT);

    // Close resources
    dataset.close();
    file.close();

    return value;
}

void HDF5Handler::addWrites(int additional_writes)
{
	const std::string datasetName("writes");
    H5::H5File file;
    H5::DataSet dataset;
    int value = additional_writes; // Default value

    if(fs::exists(filename)) {
        file = H5::H5File(filename, H5F_ACC_RDWR);
    } else {
    	MPIsafe_print(std::cerr,"File " + filename + " doesn't exist.\n");
        MPIsafe_exit(-1);
    }

    if (datasetExists(filename,"writes"))
    {
        // Attempt to open the dataset
        dataset = file.openDataSet(datasetName);

        // Read the current value
        dataset.read(&value, H5::PredType::NATIVE_INT);

        // Increment the value
        value+=additional_writes;
        // std::cerr<<"WRITES IN INCREMENT WRITES: "<<value<<std::endl;
    }
    else
    {
        // If the dataset doesn't exist, create it with a default value of 1
        H5::DataSpace scalarSpace(H5S_SCALAR);
        dataset = file.createDataSet(datasetName, H5::PredType::NATIVE_INT, scalarSpace);
        // std::cerr << "Dataset " << datasetName << " created with initial value: " << value << std::endl;
    }

    // Write the (incremented or default) value back to the dataset
    dataset.write(&value, H5::PredType::NATIVE_INT);

    // Close resources
    dataset.close();
    file.close();
}

bool HDF5Handler::sim_finished(std::string path, std::string file)
{
    std::vector<double> simdata = static_readFile("simData", 0, 0, false, path + file);
    if (!simdata.empty())
    {
        for (double value : simdata)
        {
            if (std::isnan(value))
            {
                return false;
            }
        }
        return true;
    }
    return false;
}

int HDF5Handler::get_num_groups(std::string path, std::string file)
{
	std::unordered_set<int> group_local;
	int n_particles = get_num_particles(path,file);
	int single_ball_width = single_ball_widths[getDataIndexFromString("simData")];
	int width = n_particles*single_ball_width;
	std::vector<double> out = static_readFile("simData",width,0,true,path+file); // get last line
	// printVec(out);

	for (int i = 0; i < n_particles; ++i)
	{
		int out_ind = i*single_ball_width;
		group_local.insert(out[out_ind+10]);
	}
    return group_local.size();
}

int HDF5Handler::get_num_particles(std::string path, std::string file)
{
	hsize_t total_size = get_data_length(path+file,"constants");

    return (total_size*1.0)/(single_ball_widths[getDataIndexFromString("constants")]*1.0);
}

void HDF5Handler::loadConsts(std::string path,std::string file,double *R,double *m,double *moi)
{
	std::vector<double> constdata = static_readFile("constants",0,0,false,path+file);

	int j = -1;
	for (int i = 0; i < constdata.size(); i++)
	{
		if (i % 3 == 0)
		{
			j++;
			R[j] = constdata[i];
		}
		else if (i % 3 == 1)
		{
			m[j] = constdata[i];
		}
		else if (i % 3 == 2)
		{
			moi[j] = constdata[i];
		}
	}

}

// std::vector<double> readFile(const std::string datasetName) {
//     std::vector<double> data;
//     if(fs::exists(filename)) {
//         H5::H5File file(filename, H5F_ACC_RDONLY);
//         H5::DataSet dataset = file.openDataSet(datasetName);
//         H5::DataSpace dataspace = dataset.getSpace();

//         hsize_t dims_out[1];
//         dataspace.getSimpleExtentDims(dims_out, NULL);
//         data.resize(dims_out[0]);

//         dataset.read(&data[0], H5::PredType::NATIVE_DOUBLE);
//         file.close();
//     }else{
//     	std::cerr<<"File '"<<filename<<"' does not exist."<<std::endl;
//     }
//     return data;
// }

void HDF5Handler::attachMetadataToDataset(const std::string& metadata, const std::string& datasetName)
{
    // Initialize the HDF5 library
	if(fs::exists(filename)) {
	    H5::H5File file(filename, H5F_ACC_RDWR);
		H5::DataSet dataset;
	    // Open the specified dataset
	    if (datasetExists(filename,datasetName)){
	    	dataset = file.openDataSet(datasetName);
	    	// Check if the attribute's dataspace exists
		    if (attributeExists(dataset, "metadata")) {
		        // std::cerr << "DECCOHDF5 Warning: Attribute 'metadata' already exists for the dataset." << std::endl;
		        dataset.close();
		        file.close();
		        return;
		    }
	    }else{
	    	std::vector<double> dummy;
	    	dataset = createDataSet(dummy,datasetName);
	    }

	    // Create a string data type for the attribute
	    H5::StrType strType(H5::PredType::C_S1, H5T_VARIABLE);



	    // Create a dataspace for the attribute
	    H5::DataSpace attrSpace = H5::DataSpace(H5S_SCALAR);

	    // Create the attribute and write the metadata
	    H5::Attribute metadataAttr = dataset.createAttribute("metadata", strType, attrSpace);
	    metadataAttr.write(strType, metadata);

	    // Close resources
	    metadataAttr.close();
	    attrSpace.close();
	    dataset.close();
	    file.close();
    }else{
    	MPIsafe_print(std::cerr,"File '"+filename+"' does not exist.\n");
    }
    return;
}

void HDF5Handler::attachSimMetadataToDataset(const std::string& metadata, const std::string& metadataName, \
							const std::string& datasetName)
{
    // Initialize the HDF5 library
	H5::H5File file;
	if(!fs::exists(filename))
	{
		file = H5::H5File(filename, H5F_ACC_TRUNC);
	}
	else
	{
    	file = H5::H5File(filename, H5F_ACC_RDWR);
	}

	H5::DataSet dataset;
    // Open the specified dataset
    if (datasetExists(filename,datasetName)){
    	dataset = file.openDataSet(datasetName);
    	// Check if the attribute's dataspace exists
	    if (attributeExists(dataset, metadataName)) {
	        // std::cerr << "DECCOHDF5 Warning: Attribute 'metadata' already exists for the dataset." << std::endl;
	        dataset.close();
	        file.close();
	        return;
	    }
    }else{
    	std::vector<double> dummy;
    	dataset = createDataSet(dummy,datasetName);
    }
    // Create a string data type for the attribute
    H5::StrType strType(H5::PredType::C_S1, H5T_VARIABLE);



    // Create a dataspace for the attribute
    H5::DataSpace attrSpace = H5::DataSpace(H5S_SCALAR);

    // Create the attribute and write the metadata
    H5::Attribute metadataAttr = dataset.createAttribute(metadataName, strType, attrSpace);
    metadataAttr.write(strType, metadata);
    // Close resources
    metadataAttr.close();
    attrSpace.close();
    dataset.close();
    file.close();
    // }else{
    // 	std::cout<<"File '"<<filename<<"' does not exist."<<std::endl;
    // }
    return;
}

//Non static version for reading from initialized class instance
std::string HDF5Handler::readMetadataFromDataset(const std::string& datasetName,const std::string& metadataName="metadata")
{
    std::string metadata;

    // Initialize the HDF5 library
    if(fs::exists(filename)) {
    	H5::DataSet dataset;
        H5::H5File file(filename, H5F_ACC_RDONLY);
	    // Open the specified dataset
	    if (datasetExists(filename,datasetName)){
	    	dataset = file.openDataSet(datasetName);
	    }else{
	    	MPIsafe_print(std::cerr,"dataset '"+datasetName+"' does not exist for file '"+filename+"' .\n");
	    	return ERR_RET_MET;
	    }

	    // Check if the attribute's dataspace exists
	    if (!attributeExists(dataset, metadataName)) {
	    	MPIsafe_print(std::cerr,"Attribute 'metadata' does not exist for dataset '"+datasetName+"' in file '"+filename+"' .\n");
	        dataset.close();
	        file.close();
	    	return ERR_RET_MET;
	    }

	    // Open the metadata attribute
	    H5::Attribute metadataAttr = dataset.openAttribute(metadataName);

	    // Read the metadata attribute
	    H5::StrType strType(H5::PredType::C_S1, H5T_VARIABLE);
	    metadataAttr.read(strType, metadata);

    	// Close resources
	    metadataAttr.close();
	    dataset.close();
	    file.close();
    }else{
    	MPIsafe_print(std::cerr,"File '"+filename+"' does not exist.\n");
    }

    return metadata;
}

//static version for reading when no DECCOData class instance exists
std::string HDF5Handler::readMetadataFromDataset(const std::string& datasetName,const std::string& metafile,const std::string& metadataName="metadata")
{
    std::string metadata;

    // Initialize the HDF5 library
    if(fs::exists(metafile)) {
    	H5::DataSet dataset;
        H5::H5File file(metafile, H5F_ACC_RDONLY);
	    // Open the specified dataset
	    if (datasetExists(metafile,datasetName)){
	    	dataset = file.openDataSet(datasetName);
	    }else{
	    	MPIsafe_print(std::cerr,"dataset '"+datasetName+"' does not exist for file '"+metafile+"' .\n");
	    	return ERR_RET_MET;
	    }

	    // Check if the attribute's dataspace exists
	    if (!attributeExists(dataset, metadataName)) {
	    	MPIsafe_print(std::cerr,"Attribute "+metadataName+" does not exist for dataset '"+datasetName+"' in file '"+metafile+"' .\n");
	        dataset.close();
	        file.close();
	    	return ERR_RET_MET;
	    }

	    // Open the metadata attribute
	    H5::Attribute metadataAttr = dataset.openAttribute(metadataName);

	    // Read the metadata attribute
	    H5::StrType strType(H5::PredType::C_S1, H5T_VARIABLE);
	    metadataAttr.read(strType, metadata);

    	// Close resources
	    metadataAttr.close();
	    dataset.close();
	    file.close();
    }else{
    	MPIsafe_print(std::cerr,"File '"+metafile+"' does not exist.\n");
    }



    return metadata;
}

bool HDF5Handler::isInitialized()
{
	return initialized;
}

bool HDF5Handler::datasetExists(const std::string& f, const std::string& datasetName)
{
    // Open the HDF5 file
    H5::H5File file(f, H5F_ACC_RDONLY);

    // Check if the dataset exists
    bool exists = H5Lexists(file.getId(), datasetName.c_str(), H5P_DEFAULT) > 0;
    file.close();
    return exists;
}

bool HDF5Handler::attributeExists(const H5::H5Object& object, const std::string& attributeName)
{
	return object.attrExists(attributeName);
}

H5::DataSet HDF5Handler::createDataSet(std::vector<double>& data,const std::string datasetName,
										int fileExists,int max_size)
{
	H5::H5File file;
    H5::DataSet dataset;
    H5::DataSpace dataspace;

    if (fileExists == 1)//fileExists
    {
		file = H5::H5File(filename, H5F_ACC_RDWR);
    }
    else
    {
		file = H5::H5File(filename, H5F_ACC_TRUNC);
    }
    hsize_t maxdims[1];
    hsize_t dims[1] = {data.size()};


    if (fixed)
    {
    	std::vector<double> data_write(max_size, std::nan("")); //initialize the data set with nan values (besides the initial conditions of course)
    	for (int i = 0; i < data.size(); ++i)
    	{
    		data_write[i] = data[i];
    	}

    	maxdims[0] = max_size; // Set maximum dimensions to max_size
    	// std::cout<<"maxsize: "<<max_size<<std::endl;
    	dataspace = H5::DataSpace(1, maxdims);
        dataset = file.createDataSet(datasetName, H5::PredType::NATIVE_DOUBLE,dataspace);
    	dataset.write(&data_write[0], H5::PredType::NATIVE_DOUBLE);
    }
    else
    {
    	maxdims[0] = H5S_UNLIMITED; // Set maximum dimensions to unlimited
    	dataspace = H5::DataSpace(1, dims, maxdims);
        H5::DSetCreatPropList plist;
        hsize_t chunk_dims[1] = {std::min((hsize_t)1000, (hsize_t)data.size())}; // Adjust chunk size as needed
        plist.setChunk(1, chunk_dims);
        dataset = file.createDataSet(datasetName, H5::PredType::NATIVE_DOUBLE, dataspace, plist);
    	dataset.write(&data[0], H5::PredType::NATIVE_DOUBLE);
    }

    dataspace.close();
    dataset.close();
    file.close();
    return dataset;
}

void HDF5Handler::appendDataSet(std::vector<double>& data,const std::string datasetName,size_t start,int max_size)
{
	H5::H5File file;
    H5::DataSet dataset;
    H5::DataSpace dataspace;
    if(fs::exists(filename))
    {
		file = H5::H5File(filename, H5F_ACC_RDWR);
	}
	else
	{
		MPIsafe_print(std::cerr,"File "+filename+" doesn't exist.\n");
		MPIsafe_exit(-1);
	}
    // std::cout<<"datasetName: "<<datasetName<<std::endl;
	// int i;
	// for (i = 0; i < data.size()-1; i++)
	// {
	// 	std::cout<<data[i]<<", ";
	// }
	// std::cout<<data[i]<<std::endl;
    // std::cout<<"Filename in append: "<<filename<<std::endl;
    // dataset = file.openDataSet(datasetName);
    // dataspace = dataset.getSpace();

    try {
	    dataset = file.openDataSet(datasetName);
	} catch (const H5::Exception& error) {
		MPIsafe_print(std::cerr,"H5 ERROR: "+error.getDetailMsg()+'\n');
	}

	try {
	    dataspace = dataset.getSpace();
	} catch (const H5::Exception& error) {
		MPIsafe_print(std::cerr,"H5 ERROR: "+error.getDetailMsg()+'\n');
	}

    // Get current size of the dataset
    hsize_t dims_out[1];
    if (fixed)
    {
    	dims_out[0] = max_size;
    }
    else
    {
    	dataspace.getSimpleExtentDims(dims_out, NULL);
    }

    // Extend the dataset to hold the new data
    hsize_t size[1] = {dims_out[0] + data.size()};
    if (!fixed)
    {
    	dataset.extend(size);
    }

    // Select the extended part of the dataset
    dataspace = dataset.getSpace();
    hsize_t offset[1];
    if (fixed)
    {

    	offset[0] = {start};
    }
    else
    {

    	offset[0] = {dims_out[0]};
    }
    hsize_t dimsextend[1] = {data.size()};
    dataspace.selectHyperslab(H5S_SELECT_SET, dimsextend, offset);

    // Write the data to the extended part of the dataset
    H5::DataSpace memspace(1, dimsextend);
    dataset.write(&data[0], H5::PredType::NATIVE_DOUBLE, memspace, dataspace);

    dataspace.close();
    dataset.close();
    memspace.close();
    file.close();
}

bool HDF5Handler::deleteData()
{
	bool result = false;
	try {
        if (std::filesystem::remove(filename)) {
        	std::string message = "File '"+filename+"' deleted successfully.\n";
        	MPIsafe_print(std::cerr,message);
        	result = true;
        } else {
        	std::string message = "File '"+filename+"' not found or could not be deleted.\n";
        	MPIsafe_print(std::cerr,message);
        	MPIsafe_exit(-1);
        }
    } catch (const std::filesystem::filesystem_error& ex) {
    	std::stringstream message;
    	message <<"Filesystem error: "<<ex.what()<<'\n';
        MPIsafe_print(std::cerr,message.str());
        MPIsafe_exit(-1);
    }

    return result;
}

bool DECCOData::writeH5(std::vector<double> &data, std::string data_type)
{
	int data_index = getDataIndexFromString(data_type);
	//if data_index is less than zero a bad data_type was input and write doesn't happen
	if (data_index < 0)
	{
		return 0;
	}

	//Has the HDF5 handler been initiated yet?
	if (!H.isInitialized())
	{
		H = HDF5Handler(filename,fixed);
	}

	if (fixed)
	{
		H.createAppendFile(data,data_type,written_so_far[data_index],max_size[data_index]);
		written_so_far[data_index] += data.size();
		// std::cout<<data_type<<": "<<written_so_far[data_index]<<" / "<<max_size[data_index]<<std::endl;
	}
	else
	{
		H.createAppendFile(data,data_type);
	}

	H.attachMetadataToDataset(genMetaData(data_index),data_type);

	return 1;
}

#endif
