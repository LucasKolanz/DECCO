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

std::string DECCOData::genMetaData(int data_index)
{
	if (data_index == 0)//simData
	{
		return genSimDataMetaData();
	}
	else if (data_index == 1)//energy
	{
		return genEnergyMetaData();
	}
	else if (data_index == 2)//constants
	{
		return genConstantsMetaData();
	}
	else if (data_index == 3)//timing
	{
		return genTimingMetaData();
	}
	MPIsafe_print(std::cerr,"DECCOData ERROR: data_index '"+std::to_string(data_index)+"' is out of range.\n");
	return "DECCOData ERROR";
}

std::string DECCOData::genSimDataMetaData()
{
	std::string meta_data = "";
	if (h5data)
	{
		#ifdef HDF5_ENABLE
			meta_data = H.genSimDataMetaData(widths[getDataIndexFromString("simData")]);
		#else
			return "ERROR in genSimDataMetaData";
		#endif
	}
	else if (csvdata)
	{
		meta_data = C.genSimDataMetaData(num_particles);
	}
	return meta_data;
}

std::string DECCOData::genConstantsMetaData()
{
	std::string meta_data = "";
	if (h5data)
	{
		#ifdef HDF5_ENABLE
			meta_data = H.genConstantsMetaData(widths[getDataIndexFromString("constants")]);
		#else
			return "ERROR in genConstantsMetaData";
		#endif
	}
	else if (csvdata)
	{
		meta_data = C.genConstantsMetaData();
	}
	return meta_data;
}

std::string DECCOData::genEnergyMetaData()
{
	std::string meta_data = "";
	if (h5data)
	{
		#ifdef HDF5_ENABLE
			meta_data = H.genEnergyMetaData(widths[getDataIndexFromString("energy")]);
		#else
			return "ERROR in genEnergyMetaData";
		#endif
	}
	else if (csvdata)
	{
		meta_data = C.genEnergyMetaData();
	}
	return meta_data;
}

std::string DECCOData::genTimingMetaData()
{
	std::string meta_data = "";
	if (h5data)
	{
		#ifdef HDF5_ENABLE
			meta_data = H.genTimingMetaData(widths[getDataIndexFromString("timing")]);
		#else
			return "ERROR in genTimingMetaData";
		#endif
	}
	else if (csvdata)
	{
		meta_data = C.genTimingMetaData();
	}
	return meta_data;
}
