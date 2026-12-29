/**
 * @file DECCOData.hpp
 * @brief Legacy handlers, flat-buffer compatibility interface and stage discovery.
 * @details The original simulation output path passes flat numeric buffers to the CSV or HDF5
 * handler. Use decco::io::open_trajectory() when a caller needs the same frame representation for
 * both schemas.
 * @see @ref decco_data_guide
 * @ingroup decco_data
 */

#pragma once
#ifndef DECCODATA_HPP
#define DECCODATA_HPP

#include <vector>

#include "../utilities/vec3.hpp"

#ifdef HDF5_ENABLE
	#include "H5Cpp.h"
#endif

/// @brief Error sentinel for legacy metadata reads.
#define ERR_RET_MET "ERROR RETRIEVING METADATA"

/// @brief Historical buffer constant, independent of v2 outputBufferFrames.
const int bufferlines = 10;
/// @brief Number of legacy table categories.
const int num_data_types = 4;
/// @brief Table names in legacy index order.
const std::string data_types[num_data_types] = {"simData","energy","constants","timing"};
/// @brief Base record sizes before scaling simData by the particle count.
const int single_ball_widths[num_data_types] = {11,6,3,2};

/**
 * @brief Looks up a legacy table name.
 * @param[in] data_index Legacy table index in data_types.
 * @return Table name or DECCOData ERROR for an invalid index.
 */
std::string getDataStringFromIndex(const int data_index);
/**
 * @brief Looks up the index of a legacy table.
 * @param[in] data_type Legacy table name in data_types.
 * @return Zero-based index or -1 for an unknown table.
 */
int getDataIndexFromString(std::string data_type);
/**
 * @brief Extracts the common stage prefix.
 * @param[in] filename Legacy data path.
 * @return Path through the last underscore and any immediately following RELAX.
 * @warning Missing underscores trigger MPIsafe_exit().
 */
std::string trimFilename(const std::string& filename);

/**
 * @brief Handles wide legacy CSV rows and headerless particle constants.
 * @ingroup decco_data
 * @see @ref decco_formats
 */
class CSVHandler
{
public:
    /// @brief Creates an uninitialized handler.
	CSVHandler();
    /// @brief Releases the handler state.
	~CSVHandler();
    /**
     * @brief Binds the handler to a stage.
     * @param[in] filename CSV prefix including the underscore and optional RELAX.
     */
	CSVHandler(std::string filename);

    /**
     * @brief Appends legacy SimData rows.
     * @param[in] data Flat sequence of values in record order.
     * @param[in] width Number of values per row.
     * @param[in] filename Common CSV output prefix.
     * @return False on a caught exception. Stream status is not checked separately.
     * @pre Supply complete rows of width 11 times the particle count.
     */
	bool writeSimData(std::vector<double> data, int width, std::string filename);

    /**
     * @brief Appends legacy Energy rows.
     * @param[in] data Flat sequence of values in record order.
     * @param[in] width Number of values per row.
     * @param[in] filename Common CSV output prefix.
     * @return False on a caught exception. Stream status is not checked separately.
     * @pre Supply complete rows of width 6.
     */
	bool writeEnergy(std::vector<double> data, int width, std::string filename);

    /**
     * @brief Appends legacy Constants rows.
     * @param[in] data Flat sequence of values in record order.
     * @param[in] width Number of values per row.
     * @param[in] filename Common CSV output prefix.
     * @return False on a caught exception. Stream status is not checked separately.
     * @pre Supply complete rows of width 3.
     */
	bool writeConstants(std::vector<double> data, int width, std::string filename);

    /**
     * @brief Counts particles from the constants table.
     * @param[in] path Directory prefix including the trailing separator.
     * @param[in] filename Stage filename relative to the directory.
     * @return Number of nonblank rows, or zero if the file cannot be opened.
     */
	static int get_num_particles(std::string path, std::string filename);
	
    /**
     * @brief Counts distinct group labels.
     * @param[in] path Directory prefix including the trailing separator.
     * @param[in] filename Stage filename relative to the directory.
     * @return Number of labels in the final CSV row.
     */
	static int get_num_groups(std::string path, std::string filename);

    /**
     * @brief Copies intrinsic properties into caller-owned arrays.
     * @param[in] path Directory prefix including the trailing separator.
     * @param[in] file Stage filename relative to the directory.
     * @param[out] R Radii [cm].
     * @param[out] m Masses [g].
     * @param[out] moi Moments of inertia [g cm²].
     * @pre Each output array holds at least one entry per particle.
     */
	static void loadConsts(const std::string& path,const std::string& file,double *R,double *m,double *moi);

    /**
     * @brief Decodes the last CSV row.
     * @param[in] path Directory prefix including the trailing separator.
     * @param[in] file Stage filename relative to the directory.
     * @param[out] pos Particle centers [cm].
     * @param[out] w Angular velocities [rad/s].
     * @param[out] vel Linear velocities [cm/s].
     * @param[out] group Group labels.
     * @pre Each output array holds one entry per particle. Supply a populated row.
     */
	static void loadCSVSimData(const std::string& path,const std::string& file,vec3 *pos,vec3 *w,vec3 *vel, int *group);

    /**
     * @brief Reads the final simData row for a stage.
     * @param[in] path Directory prefix including the trailing separator.
     * @param[in] file Stage filename relative to the directory.
     * @return Unparsed CSV row.
     */
	static std::string get_last_line(const std::string& path, const std::string& file);

    /**
     * @brief Describes the legacy SimData layout.
     * @param[in] num_particles Particle count for this stage.
     * @return CSV column names with a trailing newline.
     */
    std::string genSimDataMetaData(int num_particles);

    /**
     * @brief Describes the legacy Constants layout.
     * @return An empty string because this table has no header.
     */
	std::string genConstantsMetaData();

    /**
     * @brief Describes the legacy Energy layout.
     * @return CSV column names with a trailing newline.
     */
	std::string genEnergyMetaData();
    /**
     * @brief Describes the legacy Timing layout.
     * @return An empty string because this table has no header.
     */
	std::string genTimingMetaData();
    /**
     * @brief Removes the legacy trajectory, constants and energy files.
     * @return True on successful removal.
     * @warning A missing target or removal failure can terminate the process.
     */
	bool deleteData();
    /// @brief Reports whether the handler was constructed with a filename.
	bool isInitialized();

private:
	std::string filename; ///< CSV stage prefix.
	bool initialized = false; ///< True when bound to a filename.
};

#ifdef HDF5_ENABLE
/**
 * @brief Handles flat legacy HDF5 datasets. All offsets and lengths count elements.
 * @ingroup decco_data
 * @see @ref decco_formats
 */
class HDF5Handler {
    public:
        /// @brief Creates an uninitialized handler.
    	HDF5Handler();
        /// @brief Releases the handler state.
    	~HDF5Handler();
        /**
         * @brief Binds the handler to a stage.
         * @param[in] filename Full HDF5 path.
         * @param[in] fixed True for preallocated datasets.
         */
        HDF5Handler(std::string filename,bool fixed);

        /**
         * @brief Creates the file or dataset when missing, otherwise appends or updates values.
         * @param[in] data Flat sequence of values in record order.
         * @param[in] datasetName Legacy HDF5 dataset name.
         * @param[in] start Element offset for existing fixed storage.
         * @param[in] maxdim Capacity in elements when creating fixed storage.
         */
        void createAppendFile(std::vector<double>& data,const std::string datasetName,
        						size_t start,hsize_t maxdim);
        /**
         * @brief Reads a range from a flat dataset.
         * @param[in] datasetName Legacy HDF5 dataset name.
         * @param[in] start Zero-based offset in elements.
         * @param[in] len Requested element count. Zero or an oversized count reads the remainder.
         * @return Values in storage order, or an empty vector for a missing file or offset beyond the extent.
         */
		std::vector<double> readFile(const std::string datasetName, hsize_t start, hsize_t len);

        /**
         * @brief Reads a flat range without a bound handler.
         * @param[in] datasetName Legacy HDF5 dataset name.
         * @param[in] start Zero-based offset in elements.
         * @param[in] len Requested element count. Zero or an oversized count reads the remainder.
         * @param[in] neg_offset When true, the first index is the extent minus start.
         * @param[in] readfile Full HDF5 path.
         * @return Values in storage order.
         */
		static std::vector<double> static_readFile(const std::string datasetName, hsize_t start=0, 
												hsize_t len=0,bool neg_offset=false,std::string readfile="");
        /**
         * @brief Decodes the final allocated HDF5 row, including any unused capacity.
         * @param[in] path Directory prefix including the trailing separator.
         * @param[in] file Stage filename relative to the directory.
         * @param[out] pos Particle centers [cm].
         * @param[out] w Angular velocities [rad/s].
         * @param[out] vel Linear velocities [cm/s].
         * @param[out] group Group labels.
         * @pre Each output array holds one entry per particle.
         */
		static void loadh5SimData(const std::string path, const std::string file,vec3 *pos,vec3 *w,vec3 *vel,int *group);

        /**
         * @brief Measures the allocated dataset extent.
         * @param[in] readfile Full HDF5 path.
         * @param[in] datasetName Legacy HDF5 dataset name.
         * @return Element count including any unused capacity.
         */
		static hsize_t get_data_length(std::string readfile,std::string datasetName);
        /**
         * @brief Reads the legacy writes counter.
         * @param[in] path Directory prefix including the trailing separator.
         * @param[in] f HDF5 filename.
         * @return Recorded count, or zero if the dataset is absent.
         */
		int readWrites(const std::string path, const std::string f);

        /**
         * @brief Creates or increments the writes counter.
         * @param[in] additional_writes Number of additional saves.
         */
		void addWrites(int additional_writes);

        /**
         * @brief Applies the historical NaN completion check.
         * @param[in] path Directory prefix including the trailing separator.
         * @param[in] file Stage filename relative to the directory.
         * @return True for a nonempty simData dataset containing no NaNs.
         */
	    static bool sim_finished(std::string path, std::string file);

        /**
         * @brief Counts particles from the constants table.
         * @param[in] path Directory prefix including the trailing separator.
         * @param[in] file Stage filename relative to the directory.
         * @return Number of constants elements divided by three (constsants width).
         */
		static int get_num_particles(std::string path, std::string file);
		
        /**
         * @brief Counts distinct group labels.
         * @param[in] path Directory prefix including the trailing separator.
         * @param[in] file Stage filename relative to the directory.
         * @return Number of labels in the final allocated trajectory row. Use a fully populated file.
         */
		static int get_num_groups(std::string path, std::string file);

        /**
         * @brief Copies intrinsic properties into caller-owned arrays.
         * @param[in] path Directory prefix including the trailing separator.
         * @param[in] file Stage filename relative to the directory.
         * @param[out] R Radii [cm].
         * @param[out] m Masses [g].
         * @param[out] moi Moments of inertia [g cm²].
         * @pre Each output array holds at least one entry per particle.
         */
		static void loadConsts(std::string path,std::string file,double *R,double *m,double *moi);

        /**
         * @brief Attaches the standard metadata attribute.
         * @param[in] metadata Text to store.
         * @param[in] datasetName Legacy HDF5 dataset name.
         */
        void attachMetadataToDataset(const std::string& metadata, const std::string& datasetName);

        /**
         * @brief Attaches a named simulation attribute.
         * @param[in] metadata Text to store.
         * @param[in] metadataName String attribute name.
         * @param[in] datasetName Legacy HDF5 dataset name.
         */
        void attachSimMetadataToDataset(const std::string& metadata, const std::string& metadataName, \
        							const std::string& datasetName);

        /**
         * @brief Reads a string attribute from the bound file.
         * @param[in] datasetName Legacy HDF5 dataset name.
         * @param[in] metadataName String attribute name.
         * @return Attribute text or ERR_RET_MET for missing metadata.
         */
		std::string readMetadataFromDataset(const std::string& datasetName,const std::string& metadataName);

        /**
         * @brief Reads a string attribute from a specified file.
         * @param[in] datasetName Legacy HDF5 dataset name.
         * @param[in] metafile Full HDF5 path.
         * @param[in] metadataName String attribute name.
         * @return Attribute text or ERR_RET_MET for missing metadata.
         */
		static std::string readMetadataFromDataset(const std::string& datasetName,const std::string& metafile,
													const std::string& metadataName);
        /**
         * @brief Extends a dataset or writes at a fixed offset.
         * @param[in] data Flat sequence of values in record order.
         * @param[in] datasetName Legacy HDF5 dataset name.
         * @param[in] start Element offset used only for fixed storage.
         * @param[in] max_size Legacy size argument. Fixed writes use the existing extent.
         */
		void appendDataSet(std::vector<double>& data,const std::string datasetName,size_t start=0,int max_size=-1);

        /// @brief Reports whether the handler was constructed with a filename.
		bool isInitialized();

        /**
         * @brief Checks for a named dataset.
         * @param[in] f Full HDF5 path.
         * @param[in] datasetName Legacy HDF5 dataset name.
         * @return True when found.
         */
        static bool datasetExists(const std::string& f, const std::string& datasetName);

        /**
         * @brief Checks for a named attribute.
         * @param[in] object Borrowed HDF5 object.
         * @param[in] attributeName Attribute name.
         * @return True when found.
         */
        static bool attributeExists(const H5::H5Object& object, const std::string& attributeName);
        /**
         * @brief Describes the legacy SimData layout.
         * @param[in] width Number of values per row.
         * @return Dataset description with row width.
         */
    	std::string genSimDataMetaData(int width);
        /**
         * @brief Describes the legacy Constants layout.
         * @param[in] width Number of values per row.
         * @return Dataset description with row width.
         */
		std::string genConstantsMetaData(int width);
        /**
         * @brief Describes the legacy Energy layout.
         * @param[in] width Number of values per row.
         * @return Dataset description with row width.
         */
		std::string genEnergyMetaData(int width);
        /**
         * @brief Describes the legacy Timing layout.
         * @param[in] width Number of values per row.
         * @return Dataset description with row width.
         */
		std::string genTimingMetaData(int width);
        /**
         * @brief Removes the associated HDF5 file.
         * @return True on successful removal.
         * @warning A missing target or removal failure can terminate the process.
         */
		bool deleteData();

        /**
         * @brief Creates a flat dataset with initial values.
         * @param[in] data Flat sequence of values in record order.
         * @param[in] datasetName Legacy HDF5 dataset name.
         * @param[in] fileExists Pass one to preserve an existing file.
         * @param[in] max_size Fixed capacity in elements.
         * @return Handle to the new dataset.
         * @warning Values other than one for fileExists truncate the target file.
         */
		H5::DataSet createDataSet(std::vector<double>& data,const std::string datasetName,
										int fileExists=0,int max_size=-1);

private:
	    std::string filename; ///< HDF5 path.
        bool fixed; ///< True for fixed storage.
        bool initialized = false; ///< True when bound to a filename.
};
#endif

/**
 * @brief Provides the historical flat-buffer interface. Use decco::io::open_trajectory() for schema detection.
 * @ingroup decco_data
 * @see @ref decco_formats
 */
class DECCOData
{
public:
	
    /// @brief Releases the handler state.
	~DECCOData();
    /**
     * @brief Configures a legacy output stage. CSV-only builds always select CSV.
     * @param[in] fname Stage path with a CSV or HDF5 extension.
     * @param[in] num_particles Particle count for this stage.
     * @param[in] writes Planned saves for fixed HDF5 output.
     * @param[in] steps Planned timing records. A positive value here or in writes selects fixed storage.
     */
	DECCOData(std::string fname, int num_particles, int writes=-1, int steps=-1);

    /**
     * @brief Copies handler objects only. Stage dimensions and counters remain unchanged.
     * @param[in] rhs Source of handler bindings.
     * @return Reference to this instance.
     */
	DECCOData& operator=(const DECCOData& rhs);

    /**
     * @brief Dispatches a flat buffer to the configured handler.
     * @param[in] data Flat sequence of values in record order.
     * @param[in] data_type Legacy table name in data_types.
     * @param[in] add_writes Positive increment for the HDF5 writes counter.
     * @return Handler status. CSV timing output is unsupported.
     */
	bool Write(std::vector<double> &data, std::string data_type,int add_writes=0);
    /**
     * @brief Reads legacy HDF5 metadata.
     * @param[in] data_index Legacy table index in data_types.
     * @return Attribute text or an error string. CSV metadata reads are unsupported.
     */
	std::string ReadMetaData(int data_index);

    /**
     * @brief Reads legacy HDF5 metadata.
     * @param[in] data_type Legacy table name in data_types.
     * @return Attribute text or an error string. CSV metadata reads are unsupported.
     */
	std::string ReadMetaData(std::string data_type);
    /**
     * @brief Reads flat legacy .h5 data.
     * @param[in] data_type Legacy table name in data_types.
     * @param[in] all True for the entire bound dataset.
     * @param[in] line Zero-based row when all is false. Negative indices are relative to configured writes.
     * @param[in] file Optional .h5 path for row reads. Defaults to the bound path.
     * @return Values in storage order.
     * @warning A .csv request terminates the process. Use decco::io::open_trajectory() for CSV.
     */
	std::vector<double> Read(std::string data_type, bool all=true, int line=-1,std::string file="");

    /**
     * @brief Writes a custom HDF5 attribute.
     * @param[in] metadata Text to store.
     * @param[in] metadataName String attribute name.
     * @param[in] datasetName Legacy HDF5 dataset name.
     * @warning Requires the HDF5 handler. Other configurations terminate execution.
     */
	void WriteMeta(const std::string& metadata, const std::string& metadataName, \
        			const std::string& datasetName);
    #ifdef HDF5_ENABLE
        /**
         * @brief Restores legacy write offsets from the HDF5 counter.
         * @param[in] path Directory prefix including the trailing separator.
         * @param[in] file Stage filename relative to the directory.
         * @return -1 when the counter fills the energy extent, otherwise the recorded count.
         */
	    int setWrittenSoFar(const std::string path, const std::string file);
    #endif
    /**
     * @brief Reads the last configured .h5 row using the current write count.
     * @param[in] path Directory prefix including the trailing separator.
     * @param[in] file Stage filename relative to the directory.
     * @param[out] pos Particle centers [cm].
     * @param[out] w Angular velocities [rad/s].
     * @param[out] vel Linear velocities [cm/s].
     * @param[out] group Group labels.
     * @pre Each output array holds one entry per particle. Supply a populated row.
     */
  	void loadSimData(const std::string path, const std::string file,vec3 *pos,vec3 *w,vec3 *vel,int *group);
    /**
     * @brief Looks up the record width.
     * @param[in] data_type Legacy table name in data_types.
     * @return Full row width in elements.
     * @pre The table name must exist in data_types.
     */
	int getWidth(std::string data_type);
    /**
     * @brief Looks up the record width.
     * @param[in] data_type Legacy table name in data_types.
     * @return Base width before multiplying simData by the particle count.
     * @pre The table name must exist in data_types.
     */
	static int getSingleWidth(std::string data_type);
    /**
     * @brief Generates format-specific column descriptions.
     * @param[in] data_index Legacy table index in data_types.
     * @return CSV header or HDF5 description for the selected table.
     */
	std::string genMetaData(int data_index);
    /// @brief Returns the CSV prefix or full HDF5 path.
	std::string getFileName();
    /**
     * @brief Creates the empty stage completion marker.
     * @return True on success.
     * @throws std::runtime_error If the marker cannot be opened.
     */
	bool writeCheckpoint();
    /**
     * @brief Removes the data selected by the active handler.
     * @return True on successful removal.
     * @warning A missing target or removal failure can terminate the process.
     */
	bool deleteData();

	std::string filename; ///< CSV prefix or HDF5 path.
private:
	
	std::string storage_type; ///< Lowercase extension supplied at construction.
	int num_particles; ///< Stage particle count.
	int writes; ///< Configured save count, updated by legacy resume.
	int steps; ///< Timing record capacity.
	int fixed_width = -1; ///< Reserved legacy width field.
	bool fixed; ///< True for fixed storage.
	bool h5data; ///< Selects legacy HDF5 dispatch.
	bool csvdata; ///< Selects legacy CSV dispatch.
	#ifdef HDF5_ENABLE
		HDF5Handler H; ///< Optional HDF5 handler.
	#endif
	CSVHandler C; ///< CSV handler.

    /// @brief Record widths in elements, indexed by legacy table.
    int widths[num_data_types] = {  single_ball_widths[0]*num_particles,\
    								single_ball_widths[1],\
    								single_ball_widths[2],\
    								single_ball_widths[3]};
    /// @brief Fixed capacities in elements, indexed by legacy table.
    int max_size[num_data_types] = {widths[0]*writes,\
    								widths[1]*writes,\
    								widths[2]*num_particles,\
    								widths[3]*steps};
    /// @brief Next write offsets in elements for fixed output.
    int written_so_far[num_data_types] = {0,0,0,0};

    /**
     * @brief Routes packed values to a legacy CSV table.
     * @param[in] data Flat sequence of values in record order.
     * @param[in] data_type Legacy table name in data_types.
     * @param[in] filename Stage prefix.
     * @return Handler status or false for unsupported tables.
     */
	bool writeCSV(std::vector<double> &data, std::string data_type, std::string filename);

	#ifdef HDF5_ENABLE
        /**
         * @brief Writes a flat dataset and attaches column metadata.
         * @param[in] data Flat sequence of values in record order.
         * @param[in] data_type Legacy table name in data_types.
         * @return False for an unknown table and true after successful dispatch.
         */
		bool writeH5(std::vector<double> &data, std::string data_type);
	#endif

};

/**
 * @brief Selects a legacy restart candidate.
 * @param[in] path Directory prefix including the trailing separator.
 * @param[in] index Particle count, or a negative value to search in descending order.
 * @param[in] relax Selects names with the RELAX prefix.
 * @return Stage path or an empty string if the search finds no candidate.
 * @warning For negative indices rank zero can delete unmarked CSV sets and disconnected unmarked HDF5 files.
 * @note All ranks must participate in the automatic search to receive the selected name.
 */
std::string find_restart_point(std::string path, const int index,bool relax=false);
/**
 * @brief Searches for a matching legacy CSV or HDF5 path.
 * @param[in] path Directory prefix including the trailing separator.
 * @param[in] index Particle count in the filename.
 * @param[in] relax Selects names with the RELAX prefix.
 * @return First matching path in directory iteration order.
 * @warning Exits the process if no matching file exists.
 */
std::string find_file_name(std::string path,int index,bool relax=false);
/**
 * @brief Removes a file if present.
 * @param[in] delete_me Path to remove.
 */
void delete_file(const std::string& delete_me);

#endif