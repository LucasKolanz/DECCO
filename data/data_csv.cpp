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

CSVHandler::CSVHandler()=default;
CSVHandler::~CSVHandler(){};
CSVHandler::CSVHandler(std::string filename) : filename(filename)
{
	initialized = true;
}

bool CSVHandler::isInitialized()
{
	return initialized;
}

std::string CSVHandler::get_last_line(const std::string& path, const std::string& file)
{
	std::string filenameBase = trimFilename(file);
	std::string simDataFile = path + filenameBase + "simData.csv";

    if (auto simDataStream = std::ifstream(simDataFile, std::ifstream::in)) {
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

        std::string message("Could not open simData file: "+simDataFile+"... Exiting program.\n");
        MPIsafe_print(std::cerr,message);
        MPIsafe_exit(EXIT_FAILURE);
        return "ERROR"; //This shouldn't return but not returning anything is giving a warning
    }
}

void CSVHandler::loadCSVSimData(const std::string& path,const std::string& file,vec3 *pos,vec3 *w,vec3 *vel,int *group)
{
	std::string lineElement;
    // Get number of balls in file
    int num_particles = get_num_particles(path,file);

    std::string line = get_last_line(path,file);

    std::stringstream chosenLine(line);  // This is the last line of the read file, containing all data
                                         // for all balls at last time step

    int lineWidth = DECCOData::getSingleWidth("simData");
    // Get position and angular velocity data:
    for (int A = 0; A < num_particles; A++)
    {
        for (int i = 0; i < 3; i++)  // Position
        {
            std::getline(chosenLine, lineElement, ',');
            pos[A][i] = std::stod(lineElement);
        }
        for (int i = 0; i < 3; i++)  // Angular Velocity
        {
            std::getline(chosenLine, lineElement, ',');
            w[A][i] = std::stod(lineElement);
        }
        std::getline(chosenLine, lineElement, ',');  // Angular velocity magnitude skipped
        for (int i = 0; i < 3; i++)                  // velocity
        {
            std::getline(chosenLine, lineElement, ',');
            vel[A][i] = std::stod(lineElement);
        }
        std::getline(chosenLine,lineElement,',');
        group[A] = std::stod(lineElement);

        // for (int i = 0; i < lineWidth - 10; i++)  // We used 11 elements. This skips the rest.
        // {
        //     std::getline(chosenLine, lineElement, ',');
        //     std::cerr<<"TESTTESTTEST"<<std::endl;
        // }

    }
    // exit(0);
}

void CSVHandler::loadConsts(const std::string& path,const std::string& file,double *R,double *m,double *moi)
{
	std::string filenameBase = trimFilename(file);
	int num_particles = CSVHandler::get_num_particles(path,file);
	if (R != nullptr && m != nullptr && moi != nullptr)
	{
    	// Get radius, mass, moi:
	    std::string constantsFilename = path + filenameBase + "constants.csv";
	    if (auto ConstStream = std::ifstream(constantsFilename, std::ifstream::in)) {
	        std::string line, lineElement;
	        for (int A = 0; A < num_particles; A++) {
	            std::getline(ConstStream, line);  // Ball line.
	            std::stringstream chosenLine(line);
	            std::getline(chosenLine, lineElement, ',');  // Radius.
	            R[A] = std::stod(lineElement);
	            std::getline(chosenLine, lineElement, ',');  // Mass.
	            m[A] = std::stod(lineElement);
	            std::getline(chosenLine, lineElement, ',');  // Moment of inertia.
	            moi[A] = std::stod(lineElement);
	        }
	    } else {
	        MPIsafe_print(std::cerr,"Could not open constants file: " + constantsFilename + " ... Exiting program.\n");
	        MPIsafe_exit(EXIT_FAILURE);
	    }

	}
	else
	{
		MPIsafe_print(std::cerr,"ERROR: one or more of R, m, and/or moi are nullptr.");
	}
}

int CSVHandler::get_num_groups(std::string path, std::string filename)
{
	std::unordered_set<int> group_local;
	std::string lineElement;
    // Get number of balls in file
    int num_particles = get_num_particles(path,filename);

    std::string line = get_last_line(path,filename);

    std::stringstream chosenLine(line);  // This is the last line of the read file, containing all data
                                         // for all balls at last time step

    int lineWidth = DECCOData::getSingleWidth("simData");
    // Get position and angular velocity data:
    for (int A = 0; A < num_particles; A++)
    {
        for (int i = 0; i < 10; i++)                  // group
        {
            std::getline(chosenLine, lineElement, ',');
        }
        std::getline(chosenLine,lineElement,',');
        group_local.insert(std::stod(lineElement));

    }
    return group_local.size();
}

int CSVHandler::get_num_particles(std::string path, std::string filename)
{

	filename = trimFilename(filename);

	std::string constantsFilename = path + filename + "constants.csv";
    std::ifstream file(constantsFilename);
    if (!file.is_open()) return 0;

    int linecount = 0;
    std::string line;

    while (std::getline(file, line)) {
        // Check if the line has any non-whitespace characters
        bool nonempty = false;
        for (char c : line) {
            if (!std::isspace(static_cast<unsigned char>(c))) {
                nonempty = true;
                break;
            }
        }
        if (nonempty) ++linecount;
    }

    return linecount;
}

bool CSVHandler::writeSimData(std::vector<double> data, int width, std::string filename)
{
	filename += "simData.csv";
	try
	{
		std::string meta = "";
		if (!fs::exists(filename))
		{
			int num_particles = width/single_ball_widths[0];
			meta = genSimDataMetaData(num_particles);
		}

		std::ofstream simWrite;
		simWrite.open(filename, std::ofstream::app);
		simWrite << std::setprecision(std::numeric_limits<double>::max_digits10);


		simWrite << meta;

		for (int i = 0; i < data.size(); ++i)
		{
			if (i%width == width-1)
			{
				simWrite << data[i] << '\n';
			}
			else
			{
				simWrite << data[i] << ',';
			}
		}
		simWrite.close();
	}
	catch(const std::exception& e)
	{
		return 0;
	}

	return 1;
}

bool CSVHandler::writeEnergy(std::vector<double> data, int width, std::string filename)
{
	filename += "energy.csv";
	try
	{
		std::string meta = "";

		if (!fs::exists(filename))
		{
			int num_particles = width/single_ball_widths[1];
			meta = genEnergyMetaData();
		}

		std::ofstream energyWrite;
		energyWrite.open(filename, std::ofstream::app);
		energyWrite << std::setprecision(std::numeric_limits<double>::max_digits10);

		energyWrite << meta;

		for (int i = 0; i < data.size(); ++i)
		{
			if (i%width == width-1)
			{
				energyWrite << data[i] << '\n';
			}
			else
			{
				energyWrite << data[i] << ',';
			}
		}
		energyWrite.close();
	}
	catch(const std::exception& e)
	{
		return 0;
	}

	return 1;
}

bool CSVHandler::writeConstants(std::vector<double> data, int width, std::string filename)
{
	filename += "constants.csv";
	try
	{
		//Consts has no meta data for csv
		// std::string meta = "";

		// if (!fs::exists(filename))
		// {
		// 	int num_particles = width/single_ball_widths[2];
		// 	meta = genConstantsMetaData();
		// }

		std::ofstream constsWrite;
		constsWrite.open(filename, std::ofstream::app);
		constsWrite << std::setprecision(std::numeric_limits<double>::max_digits10);

		for (int i = 0; i < data.size(); ++i)
		{
			if (i%width == width-1)
			{
				constsWrite << data[i] << '\n';
			}
			else
			{
				constsWrite << data[i] << ',';
			}
		}
		constsWrite.close();
	}
	catch(const std::exception& e)
	{
		return 0;
	}

	return 1;
}

// bool CSVHandler::writeTiming(std::vector<double> data, int width, std::string filename)
// {
// 	filename += "timing.csv";
// 	try
// 	{
// 		std::ofstream constsWrite;
// 		constsWrite.open(filename, std::ofstream::app);

// 		if (!fs::exists(filename))
// 		{
// 			int num_particles = width/single_ball_widths[1];
// 			constsWrite << genEnergyMetaData();
// 		}

// 		for (int i = 0; i < data.size(); ++i)
// 		{
// 			if (i%width == width-1)
// 			{
// 				constsWrite << data[i] << '\n';
// 			}
// 			else
// 			{
// 				constsWrite << data[i] << ',';
// 			}
// 		}
// 	}
// 	catch{
// 		constsWrite.close();
// 		return 0;
// 	}

// 	constsWrite.close();
// 	return 1;
// }

bool CSVHandler::deleteData()
{
	bool simData_result = false;
	bool consts_result = false;
	bool energy_result = false;
	std::cerr<<"filename base: "<<filename<<std::endl;
	try {
		std::string simData_filename = filename+"simData.csv";
        if (std::filesystem::remove(simData_filename)) {
        	std::string message = "File '"+simData_filename+"' deleted successfully.\n";
        	MPIsafe_print(std::cerr,message);
        	simData_result = true;
        } else {
        	std::string message = "File '"+simData_filename+"' not found or could not be deleted.\n";
        	MPIsafe_print(std::cerr,message);
        	MPIsafe_exit(-1);
        }
    } catch (const std::filesystem::filesystem_error& ex) {
    	std::stringstream message;
    	message <<"Filesystem error: "<<ex.what()<<'\n';
        MPIsafe_print(std::cerr,message.str());
        MPIsafe_exit(-1);
    }

    try {
		std::string constants_filename = filename+"constants.csv";
        if (std::filesystem::remove(constants_filename)) {
        	std::string message = "File '"+constants_filename+"' deleted successfully.\n";
        	MPIsafe_print(std::cerr,message);
        	consts_result = true;
        } else {
        	std::string message = "File '"+constants_filename+"' not found or could not be deleted.\n";
        	MPIsafe_print(std::cerr,message);
        	MPIsafe_exit(-1);
        }
    } catch (const std::filesystem::filesystem_error& ex) {
    	std::stringstream message;
    	message <<"Filesystem error: "<<ex.what()<<'\n';
        MPIsafe_print(std::cerr,message.str());
        MPIsafe_exit(-1);
    }

    try {
		std::string energy_filename = filename+"energy.csv";
        if (std::filesystem::remove(energy_filename)) {
        	std::string message = "File '"+energy_filename+"' deleted successfully.\n";
        	MPIsafe_print(std::cerr,message);
        	energy_result = true;
        } else {
        	std::string message = "File '"+energy_filename+"' not found or could not be deleted.\n";
        	MPIsafe_print(std::cerr,message);
        	MPIsafe_exit(-1);
        }
    } catch (const std::filesystem::filesystem_error& ex) {
    	std::stringstream message;
    	message <<"Filesystem error: "<<ex.what()<<'\n';
        MPIsafe_print(std::cerr,message.str());
        MPIsafe_exit(-1);
    }

    return simData_result && consts_result && energy_result;
}

bool DECCOData::writeCSV(std::vector<double> &data, std::string data_type, std::string filename)
{
	if (getDataIndexFromString(data_type) == 0) //simData
	{
		return C.writeSimData(data,widths[0],filename);
	}
	else if (getDataIndexFromString(data_type) == 1) //energy
	{
		return C.writeEnergy(data,widths[1],filename);
	}
	else if (getDataIndexFromString(data_type) == 2) //consts
	{
		return C.writeConstants(data,widths[2],filename);
	}
	// else if (getDataIndexFromString(data_type) == 1) //timing
	// {
	// 	return C.writeTiming(data,filename);
	// }

	return 0;
}
