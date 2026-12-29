/**
 * @file data_metadata.cpp
 * @brief Generates legacy column headers and HDF5 dataset descriptions.
 * @details The legacy writers and readers share column descriptions. Changing the generated CSV
 * header also changes which files pass the exact header check in legacy_io.cpp.
 * @see @ref decco_data_guide
 * @ingroup decco_data
 */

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
#include "../utilities/MPI_utilities.hpp"

std::string CSVHandler::genSimDataMetaData(int num_particles)
{
	std::ostringstream meta_data;
	meta_data << "x0,y0,z0,wx0,wy0,wz0,wmag0,vx0,vy0,vz0,bound0";

	for (int Ball = 1; Ball < num_particles; Ball++)  // Start at 2nd ball because first one was just written^.
    {
        // std::cout<<Ball<<','<<num_particles<<std::endl;
        std::string thisBall = std::to_string(Ball);
        meta_data << ",x" + thisBall << ",y" + thisBall << ",z" + thisBall << ",wx" + thisBall
                  << ",wy" + thisBall << ",wz" + thisBall << ",wmag" + thisBall << ",vx" + thisBall
                  << ",vy" + thisBall << ",vz" + thisBall << ",bound" + thisBall;
        // std::cout << ",x" + thisBall << ",y" + thisBall << ",z" + thisBall << ",wx" + thisBall
        //           << ",wy" + thisBall << ",wz" + thisBall << ",wmag" + thisBall << ",vx" + thisBall
        //           << ",vy" + thisBall << ",vz" + thisBall << ",bound" + thisBall;

    }
    meta_data << '\n';

	return meta_data.str();
}

std::string CSVHandler::genConstantsMetaData()
{
	//There is no metadata for constant file with csv format. THis is just
	//here to be complete and stay compatable with the previous version.
	return "";
}

std::string CSVHandler::genEnergyMetaData()
{
	return "Time,PE,KE,E,p,L\n";
}

std::string CSVHandler::genTimingMetaData()
{
	//There is no metadata for timing file with csv format. THis is just
	//here to be complete and stay compatable with the previous version.
	return "";
}

#ifdef HDF5_ENABLE
std::string HDF5Handler::genSimDataMetaData(int width)
{
	std::string meta_data = "";
	meta_data = "Columns: posx[ball],posy[ball],posz[ball],wx[ball],wy[ball],wz[ball],wtot[ball],velx[ball],vely[ball],velz[ball],bound[ball]\n";
	meta_data += "rows: writes\n";
	meta_data += "row width: " + std::to_string(width);

	return meta_data;
}

std::string HDF5Handler::genConstantsMetaData(int width)
{
	std::string meta_data = "Columns: radius, mass, moment of inertia\n";
	meta_data += "rows: balls\n";
	meta_data += "row width: " + std::to_string(width);

	return meta_data;
}

std::string HDF5Handler::genEnergyMetaData(int width)
{
	std::string meta_data = "Columns: time, PE, KE, Etot, p, L\n";
	meta_data += "rows: writes\n";
	meta_data += "row width: " + std::to_string(width);
	return meta_data;
}

std::string HDF5Handler::genTimingMetaData(int width)
{
	std::string meta_data = "Columns: number of balls, time spent in sim_one_step\n";
	meta_data += "rows: sims\n";
	meta_data += "row width: " + std::to_string(width);
	return meta_data;
}
#endif

std::string DECCOData::genMetaData(int index)
{
    if (index < 0 || index >= num_data_types) {
        MPIsafe_print(std::cerr, "DECCOData ERROR: data_index '"+std::to_string(index)+"' is out of range.\n");
        return "DECCOData ERROR";
    }
#ifdef HDF5_ENABLE
    if (h5data) {
        const auto width = widths[index];
        switch (index) {
            case 0: return H.genSimDataMetaData(width);
            case 1: return H.genEnergyMetaData(width);
            case 2: return H.genConstantsMetaData(width);
            case 3: return H.genTimingMetaData(width);
        }
    }
#endif
    switch (index) {
        case 0: return C.genSimDataMetaData(num_particles);
        case 1: return C.genEnergyMetaData();
        case 2: return C.genConstantsMetaData();
        case 3: return C.genTimingMetaData();
    }
    return "DECCOData ERROR";
}
