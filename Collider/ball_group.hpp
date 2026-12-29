/**
 * @defgroup decco_ball_group Ball_group and particle storage
 * @brief Describes the state owned by one aggregate or collision stage.
 * @details Start with Ball_group for particle arrays and Ball_group_attributes for configuration
 * and counts. See @ref decco_storage_guide for allocation, copying and pair remapping.
 */

/**
 * @file ball_group.hpp
 * @brief Particle, contact and stage state exposed to Collider kernels.
 * @details Ball_group owns host storage and delegates operations to the modules that implement
 * them. The array lengths follow particle, pair and group counts. The logical merge cursor can be
 * smaller than the allocated particle count.
 * @ingroup decco_ball_group
 * @see @ref decco_storage_guide
 */

// This file was originally written for SpaceLab/DECCO

// The Ball_group class is meant to encompass all the balls in an aggregate collision or formation simulation

// Authors: Job Guidos and Lucas Kolanz

#pragma once
#ifndef BALL_GROUP_HPP
#define BALL_GROUP_HPP

#include <openacc.h>
#include "simulation_io.hpp"
#include <string>
#include <cmath>
#include "../utilities/vec3.hpp"
#include "../utilities/matrix3.hpp"
#include "../utilities/MPI_utilities.hpp"
#include "../data/DECCOData.hpp"


#include <vector>
#include "rigid_body_state.hpp"
#include "jkr_initialization.hpp"

#ifdef MPI_ENABLE
    #include <mpi.h>
#endif

#ifdef EXPERIMENTAL_FILESYSTEM
    #include <experimental/filesystem>
    namespace fs = std::experimental::filesystem;
#else
    #include <filesystem>
    namespace fs = std::filesystem;
#endif

// using std::numbers::pi;
extern const int bufferlines; ///< Legacy output batch length in frames.
/// @brief Selects a constant radius or a lognormal radius distribution.
enum distributions {constant, logNorm};
/// @brief Selects the initialization and execution mode for a job.
enum simType {BPCA, BCCA, BAPA, collider, relax, custom};


constexpr double Kb = 1.380649e-16; ///< Boltzmann constant [erg/K].
constexpr double pi = 3.14159265358979311599796346854; ///< Ratio of circumference to diameter.


/**
 * @brief Holds the subset of stage parameters used by the GPU integration path.
 * @details These values are distinct from the host array inventory in ball_group_storage.cpp.
 * @ingroup decco_ball_group
 */
struct Device_attributes
{
    double kout; ///< Unloading stiffness [dyn/cm].
    double kin; ///< Loading stiffness [dyn/cm].
    double Ha; ///< Hamaker constant [erg].
    double u_s; ///< Sliding friction coefficient [dimensionless].
    double u_r; ///< Rolling friction coefficient [dimensionless].
    double h_min; ///< Minimum surface separation [cm].
    double dt; ///< Integration interval [s].
    int num_particles; ///< Number of particles.
    int num_pairs; ///< Number of unordered particle pairs.
    
};


/**
 * @brief Stores configuration, stage progress and cached particle properties.
 * @details Array extents and the merge cursor belong to the current allocation. When adding a field,
 * review assignment, growth and restart serialization separately.
 * @ingroup decco_ball_group
 */
struct Ball_group_attributes
{
    std::string project_path = ""; ///< Project location for the job.
    std::string output_folder = ""; ///< Destination directory for stage files.
    std::string data_directory = ""; ///< Base path for simulation data.
    std::string projectileName = ""; ///< Projectile input identifier.
    std::string targetName = ""; ///< Target input identifier.
    std::string output_prefix = ""; ///< Name fragment for generated output.
    std::string random_folder_template = ""; ///< Template for selecting a projectile directory.

    double radiiFraction = -1; ///< Configured radius fraction [dimensionless].
    bool v2 = false; ///< Selects the v2 output style and restart option.
    static constexpr int default_output_buffer_frames = 10; ///< Default number of saved frames per v2 batch.
    int output_buffer_frames = default_output_buffer_frames; ///< V2 batch size in saves, independent of skip.
    bool debug = false; ///< Enables additional recording during integration.
    bool write_all = false; ///< Output selection flag carried between stages.
    bool mid_sim_restart = false; ///< True when continuing inside a stage.

    // std::string out_folder;
    int num_particles = 0; ///< Number of particle slots in the current storage.
    int num_pairs = -1; ///< Number of unordered pairs, initially -1 before allocation.
    int num_particles_added = 0; ///< Next destination particle index during a merge.
    int MAXOMPthreads = 1; ///< Configured OpenMP thread limit.
    int OMPthreads = 1; ///< OpenMP thread count for the job.
    int MAXMPInodes = 1; ///< Configured upper bound for MPI execution.
    int MPInodes = 1; ///< Configured MPI node count.
    int start_index = 0; ///< Starting stage index.
    unsigned long long start_step = 1; ///< First integration update to execute.
    int relax_index = 0; ///< Input stage selected for relaxation.

    unsigned long long skip=-1; ///< Integration steps between regular saves.
    unsigned long long steps=0; ///< Exclusive upper bound of the CPU integration loop.

    double dt=-1; ///< Integration interval [s].
    double kin=-1; ///< Loading stiffness [dyn/cm].
    double kout=-1; ///< Unloading stiffness [dyn/cm].

    //Don't copy these during add_particle. These are set at the beginning (or during) of sim_looper
    int world_rank = -1; ///< MPI rank of the current process.
    int world_size = -1; ///< Number of processes in the communicator.
    // bool write_step = false;
    // bool write_step = false;

    const std::string sim_meta_data_name = "sim_info"; ///< Legacy simulation metadata attribute.

    int seed = -1; ///< Seed for a new random sequence.
    int output_width = -1; ///< Legacy output width setting.
    distributions radiiDistribution = constant; ///< Radius sampling policy.
    simType typeSim = BPCA; ///< Selected simulation mode.
    double lnSigma = 0.2; ///< Standard deviation of the natural logarithm of radius [dimensionless].

    //Variable only has an effect for BCCA simulations (typeSim = BCCA)
    //if true, projectile is copy of target, if false, projectile is taken from a 
    //different, random simulation that has already made it to this point.
    bool symmetric = true; ///< Selects symmetric growth when supported.
    bool weld = false; ///< Advances groups as rigid bodies when enabled.
    int num_groups = 1; ///< Number of declared groups, independent of the particle count.
    int num_groups_added = 0; ///< Group counter carried during assembly.

    // Useful values:
    double r_min = -1; ///< Smallest particle radius [cm].
    double r_max = -1; ///< Largest particle radius [cm].
    double m_total = -1; ///< Cached sum of particle masses [g].
    double initial_radius = -1; ///< Cached stage extent from getRadius() [cm].
    double v_collapse = 0; ///< Estimated collapse speed [cm/s].
    double v_max = -1; ///< Cached speed scale for timestep control [cm/s].
    double v_max_prev = HUGE_VAL; ///< Previous speed scale for recalibration [cm/s].
    double soc = -1; ///< Cached initial radius plus four maximum monomer radii [cm].

    ///none of these should be negative so verify they were set before using
    bool dynamicTime = false; ///< Enables adaptive timestep selection.
    double G = 6.67e-08; ///< Gravitational constant [cm³/(g s²)].
    double density = -1.0; ///< Bulk material density [g/cm³].
    double u_s = -1.0; ///< Sliding friction coefficient [dimensionless].
    double u_r = -1.0; ///< Rolling friction coefficient [dimensionless].
    double sigma = -1.0; ///< Configured Poisson ratio [dimensionless].
    double Y = -1.0; ///< Young's modulus [dyn/cm²].
    double cor = -1.0; ///< Coefficient of restitution [dimensionless].
    double simTimeSeconds = -1.0; ///< Requested duration [s].
    double timeResolution = -1.0; ///< Requested interval between recorded states [s].
    double fourThirdsPiRho = -1.0; ///< Sphere mass prefactor, four thirds times pi times density [g/cm³].
    double scaleBalls = -1.0; ///< Reference monomer radius [cm].
    double maxOverlap = -1.0 ; ///< Allowed fractional overlap [dimensionless].
    double KEfactor = -1.0; ///< Kinetic energy scale setting [dimensionless].
    double v_custom = -1.0; ///< Relative collision speed [cm/s].
    double temp = -1.0; ///< Temperature used for thermal speed selection [K].
    double eta = -1.0; ///< Requested collision energy ratio [dimensionless].
    double kConsts = -1.0; ///< Coefficient multiplying radius and squared speed in the stiffness model.
    double impactParameter = -1.0; ///< Normalized transverse offset. A negative value requests random placement.
    double Ha = -1.0; ///< Hamaker constant for van der Waals attraction [erg].
    double h_min = -1.0; ///< Minimum surface gap used by the interaction model [cm].
    double cone = -1.0; ///< Configured cone half-angle [rad].


    // Simulation Structure
    int properties = -1; ///< Number of legacy trajectory fields per particle.
    int genBalls = -1; ///< Requested number of particles to generate.
    int attempts = -1.0; ///< Placement retry setting for overlapping particles.
    int isConnectedFails = 0; ///< Number of failed connectivity checks.
    int maxConnectedFails = 10; ///< Limit on unsuccessful aggregate attempts.


    double spaceRange = -1.0; ///< Radius of the placement region [cm].
    double spaceRangeIncrement = -1.0; ///< Growth increment for the placement region.
    double z0Rot = -1.0; ///< First aggregate z rotation setting.
    double y0Rot = -1.0; ///< First aggregate y rotation setting.
    double z1Rot = -1.0; ///< Second aggregate z rotation setting.
    double y1Rot = -1.0; ///< Second aggregate y rotation setting.
    double simTimeElapsed = -1.0; ///< Elapsed simulation time in this stage [s].

    int N=-1; ///< Target particle count for growth.
    int M=-1; ///< Projectile size setting for BAPA.
    int M_min=-1; ///< Lower bound on sampled projectile size.
    int M_max=-1; ///< Upper bound on sampled projectile size.

    const time_t start = time(nullptr); ///< Object creation time for wall-clock accounting.
    time_t startProgress = 0; ///< Wall-clock reference for progress reports.
    time_t lastWrite = 0; ///< Wall-clock time of the last write update.

    /////////////////////////////////
    const double h_min_physical = 2.1e-8; ///< Reference physical surface separation [cm].
    const double max_mu = 0.5; ///< Upper friction coefficient setting [dimensionless].
    bool mu_scale = false; ///< Controls friction scaling.
    /////////////////////////////////
    // data_type 0 for hdf5 
    // data_type 1 for csv 
    int data_type = 0; ///< Storage format code, zero for HDF5 and one for CSV.
    std::string filetype = "h5"; ///< Filename extension for the selected format.
    int num_writes = 0; ///< Pending legacy write counter.

    bool allocated = false; ///< True once base host arrays are installed.

    //JKR stuff
    bool JKR = false; ///< Selects adhesive JKR contacts. Storage must also be allocated.
    double critRollingDisp = -1.0; ///< Rolling displacement setting [cm].
    double critSlidingDisp = -1.0; ///< Sliding displacement setting [cm].
    materials material = amorphousCarbon; ///< Material used to initialize JKR properties.


    /**
     * @brief Transfers selected fields between stages.
     * @param[in] other Source settings and counters.
     * @return This attributes object.
     * @warning Copies particle and group counts and the allocation flag without allocating arrays. The
     * destination keeps its pair count, MPI rank and world size. Use full Ball_group assignment to
     * replace an owning state.
     */
    Ball_group_attributes& operator=(const Ball_group_attributes& other) 
    {
        if (this != &other) // Protect against self-assignment 
        {  
            project_path = other.project_path;
            output_folder = other.output_folder;
            data_directory = other.data_directory;
            projectileName = other.projectileName;
            targetName = other.targetName;
            output_prefix = other.output_prefix;
            random_folder_template = other.random_folder_template;
            filetype = other.filetype;

            radiiFraction = other.radiiFraction;
            debug = other.debug;
            v2 = other.v2;
            output_buffer_frames = other.output_buffer_frames;
            write_all = other.write_all;
            mid_sim_restart = other.mid_sim_restart;
            allocated = other.allocated;

            num_particles = other.num_particles;
            num_particles_added = other.num_particles_added;
            num_groups = other.num_groups;
            num_groups_added = other.num_groups_added;
            MAXOMPthreads = other.MAXOMPthreads;
            OMPthreads = other.OMPthreads;
            MAXMPInodes = other.MAXMPInodes;
            MPInodes = other.MPInodes;
            start_index = other.start_index;
            start_step = other.start_step;
            relax_index = other.relax_index;

            skip = other.skip;
            steps = other.steps;

            dt = other.dt;
            kin = other.kin;
            kout = other.kout;


            seed = other.seed;
            output_width = other.output_width;
            radiiDistribution = other.radiiDistribution;
            typeSim = other.typeSim;
            symmetric = other.symmetric;
            lnSigma = other.lnSigma;

            r_min = other.r_min;
            r_max = other.r_max;
            m_total = other.m_total;
            initial_radius = other.initial_radius;
            v_collapse = other.v_collapse;
            v_max = other.v_max;
            v_max_prev = other.v_max_prev;
            soc = other.soc;
            N = other.N;
            M = other.M;
            M_min = other.M_min;
            M_max = other.M_max;

            dynamicTime = other.dynamicTime;
            G = other.G;
            density = other.density;
            weld = other.weld;
            u_s = other.u_s;
            u_r = other.u_r;
            sigma = other.sigma;
            Y = other.Y;
            cor = other.cor;
            simTimeSeconds = other.simTimeSeconds;
            timeResolution = other.timeResolution;
            fourThirdsPiRho = other.fourThirdsPiRho;
            scaleBalls = other.scaleBalls;
            maxOverlap = other.maxOverlap;
            KEfactor = other.KEfactor;
            v_custom = other.v_custom;
            temp = other.temp;
            eta = other.eta;
            kConsts = other.kConsts;
            impactParameter = other.impactParameter;
            Ha = other.Ha;
            h_min = other.h_min;
            cone = other.cone;

            properties = other.properties;
            genBalls = other.genBalls;
            attempts = other.attempts;

            spaceRange = other.spaceRange;
            spaceRangeIncrement = other.spaceRangeIncrement;
            z0Rot = other.z0Rot;
            y0Rot = other.y0Rot;
            z1Rot = other.z1Rot;
            y1Rot = other.y1Rot;
            simTimeElapsed = other.simTimeElapsed;

            // start is const, no need to copy
            startProgress = other.startProgress;
            lastWrite = other.lastWrite;
            simTimeElapsed = other.simTimeElapsed;

            // h_min_physical and max_mu are const, no need to copy
            mu_scale = other.mu_scale;
            dynamicTime = other.dynamicTime;

            data_type = other.data_type;
            num_writes = other.num_writes;
            isConnectedFails = other.isConnectedFails;
            maxConnectedFails = other.maxConnectedFails;

            //JKR stuff
            JKR = other.JKR;
            critRollingDisp = other.critRollingDisp;
            critSlidingDisp = other.critSlidingDisp;
            material = other.material;
        }
        return *this;
    }

};


/**
 * @brief Owns the particles, pair history and optional welded state of one simulation stage.
 * @details Particle arrays share an index from zero to the particle count minus one. Pair arrays use
 * the larger particle index first. Host ownership operations are implemented in
 * ball_group_storage.cpp. Collider modules receive references to this state.
 * @warning Kernel access borrows the public pointers. Never delete or rebind them independently. A
 * const member can still modify elements through these pointers.
 * @ingroup decco_ball_group
 * @see @ref decco_storage_guide
 */
class Ball_group
{
public:

    Ball_group_attributes attrs; ///< Configuration, scheduling, storage sizes and cached aggregate properties.
    Device_attributes* d_attrs = nullptr; ///< GPU execution parameters managed outside the host array inventory.

    vec3 mom = {0, 0, 0}; ///< Linear momentum accumulator [g cm/s].
    vec3 ang_mom = {
        0,
        0,
        0}; ///< Angular momentum accumulator [g cm²/s].

    double PE = 0, ///< Potential energy accumulator [erg].
           KE = 0; ///< Kinetic energy accumulator [erg].

    vec3* n_hats = nullptr; ///< Two body-frame contact directions per pair. Inactive contacts can carry NaNs.
    double* nu = nullptr; ///< Per-particle Poisson ratio [dimensionless].
    double* G = nullptr; ///< Per-particle shear modulus [dyn/cm²], distinct from the gravitational constant in attrs.
    double* E = nullptr; ///< Per-particle Young's modulus [dyn/cm²].
    double* gamma = nullptr; ///< Single-surface energy per area [erg/cm²].
    double* density = nullptr; ///< Per-particle material density [g/cm³].
    double* a0 = nullptr; ///< Equilibrium contact radius per pair [cm].
    double* reducedE = nullptr; ///< Reduced Young's modulus per pair [dyn/cm²].
    double* reducedG = nullptr; ///< Reduced shear modulus per pair [dyn/cm²].
    double* reducedGstar = nullptr; ///< Effective shear modulus per pair [dyn/cm²].
    double* reducedR = nullptr; ///< Reduced particle radius per pair [cm].
    double* reducedGamma = nullptr; ///< Combined surface energy per area per pair [erg/cm²].
    rotation* q = nullptr; ///< Particle orientation as a scalar-first unit quaternion.
    // double* Eu0 = nullptr;//0th eulerian parameter for each particle
    // double* Eu0p = nullptr;//0th eulerian half step parameter for each particle for integration
    // vec3* Eu = nullptr;//The rest of the eulerian parameters for each particle
    // vec3* Eup = nullptr;//The rest of the eulerian half step parameters for each particle for integration


    double* distances = nullptr; ///< Center separation history per unordered pair [cm].
    // double* a_store = nullptr; //pairwise
    // bool* loading_flag = nullptr; //pairwise

    vec3* pos = nullptr; ///< Particle center in world coordinates [cm].
    // vec3* phi = nullptr;
    vec3* vel = nullptr; ///< Full-step linear velocity [cm/s].
    vec3* velh = nullptr; ///< Half-step linear velocity [cm/s].
    vec3* acc = nullptr; ///< Linear acceleration [cm/s²].
    vec3* w = nullptr; ///< Particle angular velocity [rad/s].
    vec3* wh = nullptr; ///< Half-step angular velocity [rad/s].
    vec3* aacc = nullptr; ///< Angular acceleration [rad/s²].
    double* R = nullptr; ///< Particle radius [cm].
    double* m = nullptr; ///< Particle mass [g].
    double* moi = nullptr; ///< Particle moment of inertia [g cm²].

    RigidBodyState rigid; ///< Welded group vectors and particle offsets, owned by value.



    #ifdef GPU_ENABLE
        vec3* d_accsq = nullptr; ///< Device workspace for linear acceleration contributions.
        vec3* d_aaccsq = nullptr; ///< Device workspace for angular acceleration contributions.

        vec3* d_pos = nullptr; ///< Device particle positions [cm].
        vec3* d_vel = nullptr; ///< Device velocities [cm/s].
        vec3* d_velh = nullptr; ///< Device half-step velocities [cm/s].
        vec3* d_w = nullptr; ///< Device angular velocities [rad/s].
        vec3* d_wh = nullptr; ///< Device half-step angular velocities [rad/s].
        vec3* d_acc = nullptr; ///< Device linear accelerations [cm/s²].
        vec3* d_aacc = nullptr; ///< Device angular accelerations [rad/s²].
        double* d_R = nullptr; ///< Device radii [cm].
        double* d_m = nullptr; ///< Device masses [g].
        double* d_moi = nullptr; ///< Device moments of inertia [g cm²].
        double* d_distances = nullptr; ///< Device pair separations [cm].
    #endif

    int* group = nullptr; ///< Group label for each particle. Welded access requires valid rigid-state indices.


    DECCOData* data = nullptr; ///< Owned legacy writer. Copies detach it and moves transfer it.
    
    simulation_io::LegacyBuffers buffers; ///< Pending legacy output buffers. The v2 frame buffer lives in the runner.

    //Constructors
    /// @brief Creates an empty host owner with default settings and no attached output.
    Ball_group() = default;
    /**
     * @brief Allocates a particle group with unit radius and mass placeholders.
     * @param[in] nBalls Nonnegative particle count.
     * @param[in] JKR Allocate particle orientations and contact arrays when true.
     * @details Sets each radius to 1 cm, mass to 1 g and inertia to 0.4 g cm². Set physical properties
     * and initialize forces before integrating.
     * @see allocate_group() and allocate_group_JKR()
     */
    explicit Ball_group(const int nBalls,const bool JKR);
    /**
     * @brief Reads job settings and dispatches the configured initialization mode.
     * @param[in] path Directory containing input.json.
     * @param[in] index Explicit stage index for aggregation input, or a negative value for normal job
     * initialization.
     * @warning Automatic legacy restart discovery can remove incomplete output. Construction can
     * perform file I/O and terminate on invalid input.
     */
    explicit Ball_group(std::string& path,const int index=-1);
    /**
     * @brief Copies the physical state into independent host storage.
     * @param[in] rhs Source aggregate, including allocated pair history and welded vectors.
     * @post The copy has no legacy writer, pending output or pending write count.
     * @throws std::logic_error If allocated particle and pair counts disagree.
     * @see @ref decco_storage_guide
     */
    Ball_group(const Ball_group& rhs);
    /**
     * @brief Replaces host state through an independent temporary copy.
     * @param[in] rhs Source aggregate. Self-assignment leaves the object unchanged.
     * @return This group.
     * @warning Finish pending output before replacing the destination.
     */
    Ball_group& operator=(const Ball_group& rhs);
    /**
     * @brief Transfers host storage, legacy output and diagnostics.
     * @param[in,out] rhs Source left without host arrays, pending output or an attached writer.
     * @note Attribute strings can allocate during transfer.
     */
    Ball_group(Ball_group&& rhs);
    /**
     * @brief Replaces the destination and transfers ownership from another group.
     * @param[in,out] rhs Source emptied after transfer. Self-move is a no-op.
     * @return This group.
     * @warning Replacement discards the destination's pending buffers.
     */
    Ball_group& operator=(Ball_group&& rhs);
    /// @brief Releases owned host resources without recording pending snapshots.
    ~Ball_group();

    //Functions directly related to changing the state of a Ball_group
    /**
     * @brief Adds spin to one group about the aggregate center of mass.
     * @param[in] g Group label to select.
     * @param[in] angvel Angular velocity increment [rad/s].
     * @details Updates both particle spins and linear velocities using the whole aggregate center.
     */
    void wspin(const int g, const vec3& angvel) const;
    /**
     * @brief Adds rigid rotation about the aggregate center to every particle.
     * @param[in] angvel Angular velocity increment [rad/s].
     * @pre The cached total mass is positive and current.
     */
    void spin(const vec3& angvel) const;
    /**
     * @brief Adds a common velocity to all particles.
     * @param[in] vec World velocity increment [cm/s].
     */
    void kick(const vec3& vec) const;
    /**
     * @brief Translates every particle center.
     * @param[in] vec World displacement [cm].
     */
    void move(const vec3& vec) const;
    /**
     * @brief Historical separation declaration.
     * @warning No definition is supplied in the current Collider sources. Collision placement uses
     * collision_setup::moveApart().
     */
    void pushApart() const;
    /**
     * @brief Historical potential energy declaration.
     * @warning No definition is supplied in the current Collider sources. See calc_noncontact_PE() for
     * the noncontact contribution.
     */
    void updatePE();
    /**
     * @brief Positions and accelerates two collision partners using this object's settings.
     * @param[in,out] projectile Incoming aggregate.
     * @param[in,out] target Receiving aggregate.
     */
    void pos_and_vel_for_collision(Ball_group &projectile,Ball_group &target);
    /**
     * @brief Sets collision positions and velocities with this group as the target.
     * @param[in,out] projectile Incoming aggregate.
     */
    void pos_and_vel_for_collision(Ball_group &projectile);
    /**
     * @brief Selects a relative speed using the configured energy or thermal policy.
     * @param[in] projectile Incoming aggregate.
     * @param[in] target Receiving aggregate.
     * @post The selected speed is stored in attrs.v_custom [cm/s].
     */
    void overwrite_v_custom(Ball_group &projectile,Ball_group &target);
    /**
     * @brief Selects a collision speed using this group as the target.
     * @param[in] projectile Incoming aggregate.
     */
    void overwrite_v_custom(Ball_group &projectile);
    /// @brief Translates all centers so the aggregate center of mass is at the origin.
    void to_origin() const;
    /**
     * @brief Rotates positions, velocities and particle spins about the origin.
     * @param[in] axis Cartesian rotation axis.
     * @param[in] angle Rotation angle [rad].
     */
    void rotAll(const char axis, const double angle) const;

    /**
     * @brief Applies a prescribed transverse impact offset.
     * @param[in] rad1 First reference radius [cm].
     * @param[in] rad2 Second reference radius [cm].
     * @param[in] impactParam Normalized offset [dimensionless].
     * @pre Center-of-mass velocity is nonzero and nonparallel to the global z-axis.
     * @details The translation is the negative of the local second axis scaled by the sum of the radii
     * and the normalized offset.
     */
    void offset(const double& rad1, const double& rad2, const double& impactParam) const;
    /// @brief Updates group centers and body-frame particle offsets using current orientations.
    void calc_offsets_coms();
    /// @brief Completes the velocity update without recording diagnostics or output.
    void advance_velocities();
    /**
     * @brief Completes velocities and performs legacy recording when requested.
     * @param[in] write_step Nonzero for a recording step.
     * @param[in] world_rank Calling MPI rank. Rank zero handles recording.
     */
    void full_step_updates(const int write_step, const int world_rank);
    /// @brief Advances positions using half-step velocities and resets accelerations for force evaluation.
    void half_step_updates();
    /**
     * @brief Runs the legacy integration path from the requested update.
     * @param[in] start_step First integration step to execute.
     * @retval true The stage completed successfully.
     * @retval false A disconnected aggregate needs another attempt.
     */
    bool sim_looper(unsigned long long start_step);

    /**
     * @brief Initializes welded orientations, centers, offsets, masses, inertia tensors and
     * velocities.
     * @pre Allocate group storage and assign valid, populated group IDs first.
     */
    void init_weld_vectors();
    /// @brief Initializes welded translation from the particle velocities.
    void group_vel_from_monomer();
    /// @brief Initializes group angular velocity after group translation has been computed.
    void group_w_from_monomer();
    /**
     * @brief Reduces particle forces and torques into welded accelerations.
     * @param[in] step Diagnostic integration index, or -1 when unspecified.
     * @param[in] use_half_step Selects half-step angular velocity for the gyroscopic term.
     */
    void group_accs_from_monomer(int step=-1,const bool use_half_step=true);
    /**
     * @brief Computes a body-frame inertia tensor using particle offsets.
     * @param[in] group_num Group index.
     * @return Inertia about the group center [g cm²].
     */
    mat3 calc_group_moi_local(const int& group_num);
    /**
     * @brief Computes the world-frame inertia tensor about a supplied center.
     * @param[in] group_num Selected group label.
     * @param[in] group_com Group center [cm].
     * @return Inertia tensor [g cm²].
     */
    mat3 calc_group_moi_world(const int& group_num,const vec3& group_com);
    /**
     * @brief Computes the mass-weighted center of one group.
     * @param[in] group_num Group label with positive total mass.
     * @return World position [cm].
     */
    vec3 calc_group_com(const int group_num);
    /// @brief Populates the welded mass vector from particle masses and group labels.
    void set_group_masses();
    /**
     * @brief Sums the masses of particles with the requested label.
     * @param[in] group_num Group label.
     * @return Group mass [g], zero for an absent label.
     */
    double calc_group_mass(const int group_num);
    /**
     * @brief Counts distinct labels without renumbering particles.
     * @return Number of different group labels.
     */
    int count_num_groups();

    /**
     * @brief Retrieves group spin angular momentum in world coordinates.
     * @param[in] g Welded group index.
     * @return Angular momentum about the group center [g cm²/s].
     */
    vec3 get_group_L_world(int g);

    
    //Functions which calculate/set values for Ball_group
    /**
     * @brief Evaluates the van der Waals attraction magnitude for two spheres.
     * @param[in] Ra First radius [cm].
     * @param[in] Rb Second radius [cm].
     * @param[in] h Positive surface gap [cm].
     * @return Force magnitude [dyn].
     */
    inline double calc_VDW_force_mag(const double Ra, const double Rb, const double h);
    /**
     * @brief Recalculates the timestep and recording schedule.
     * @param[in] Step Current integration index.
     * @param[in] customSpeed Positive speed override [cm/s] for the spring model. JKR uses its own
     * criterion.
     */
    void calibrate_dt(int const Step, const double& customSpeed);
    /// @brief Estimates the collapse speed used in timestep calibration.
    void calc_v_collapse();
    /**
     * @brief Updates the cached maximum particle speed.
     * @return Largest velocity norm [cm/s].
     */
    [[nodiscard]] double getVelMax();
    /**
     * @brief Refreshes radius extrema, total mass, maximum speed and the cached extent used for speed
     * checks.
     * @param[in] includeRadius Recompute the initial radius from the current center of mass when true.
     * @pre Particle masses, radii and kinematics are populated for a nonempty group.
     */
    void calc_helpfuls(const bool includeRadius=true);
    /// @brief Returns the cached spatial scale used by speed checks [cm].
    double get_soc();    
    /**
     * @brief Sums linear momentum over all particles.
     * @param[in] of Legacy diagnostic label, currently unused.
     * @return Momentum vector [g cm/s].
     */
    vec3 calc_momentum(const std::string& of) const;
    /**
     * @brief Measures the aggregate extent relative to a reference point.
     * @param[in] center World reference position [cm].
     * @return For multiple particles, maximum center distance [cm]. For a singleton, its particle
     * radius [cm].
     * @pre At least one particle is present.
     */
    [[nodiscard]] double getRadius(const vec3& center) const;
    /**
     * @brief Computes the aggregate center of mass [cm].
     * @pre The cached total mass is current and positive.
     * @return World position [cm].
     */
    [[nodiscard]] vec3 getCOM() const;
    /**
     * @brief Computes center-of-mass velocity.
     * @pre The cached total mass is current and positive.
     * @return World velocity [cm/s].
     */
    [[nodiscard]] vec3 getVCOM() const;
    /// @brief Clears full-step particle velocities.
    void zeroVel() const;
    /// @brief Clears particle spins.
    void zeroAngVel() const;
    /**
     * @brief Computes the mass of a homogeneous sphere.
     * @param[in] radius Sphere radius [cm].
     * @param[in] density Material density [g/cm³].
     * @return Particle mass [g].
     */
    double calc_mass(const double& radius, const double& density);
    /**
     * @brief Computes the inertia of a solid sphere about its center.
     * @param[in] radius Sphere radius [cm].
     * @param[in] mass Particle mass [g].
     * @return Moment of inertia [g cm²].
     */
    double calc_moi(const double& radius, const double& mass);
    /// @brief Evaluates the aggregate noncontact potential energy [erg].
    double calc_noncontact_PE();
    /// @brief Updates and returns the smallest radius in a nonempty group [cm].
    [[nodiscard]] double getRmin();
    /// @brief Updates and returns the largest radius in a nonempty group [cm].
    [[nodiscard]] double getRmax();
    /// @brief Returns the smallest mass in a nonempty group [g].
    [[nodiscard]] double getMmin() const;
    /// @brief Recomputes and returns total particle mass [g], updating attrs.m_total.
    double getMass();
    /// @brief Stores and returns the number of distinct particle group labels.
    int set_num_groups();

    //Initializers
    /**
     * @brief Prepares a single-particle projectile for BPCA.
     * @return An independently owned projectile.
     */
    Ball_group BPCA_projectile_init();
    /**
     * @brief Prepares an aggregate projectile for BCCA.
     * @param[in] symmetric Use an independent copy of the target when true, otherwise load a separate
     * aggregate.
     * @return Projectile ready for the growth workflow.
     */
    Ball_group BCCA_projectile_init(const bool symmetric);
    /**
     * @brief Constructs the configured BAPA projectile.
     * @return Independently owned projectile aggregate.
     */
    Ball_group BAPA_projectile_init();
    /**
     * @brief Attaches the legacy writer for a stage.
     * @param[in] counter Stage number used in the filename.
     */
    void init_data(int counter);
    /**
     * @brief Initializes relaxation from the selected stage.
     * @param[in] path Job directory.
     */
    void relaxInit(const std::string path);
    /**
     * @brief Starts or loads an aggregate according to the recording mode.
     * @param[in] path Job directory.
     * @param[in] index Explicit input stage or a negative value for normal discovery.
     */
    void aggregationInit(const std::string path,const int index=-1);
    /**
     * @brief Configures a collision between two supplied aggregates.
     * @param[in] path Job directory.
     */
    void colliderInit(const std::string path);
    /// @brief Initializes the custom simulation mode.
    void customInit();
    /**
     * @brief Creates legacy output and records initial properties and state.
     * @param[in] counter Stage filename index.
     */
    void sim_init_write(int counter=0);
    /**
     * @brief Populates simulation settings from input.json.
     * @param[in] location Directory containing the input file.
     */
    void parse_input_file(std::string location);
    /**
     * @brief Builds a new growth stage for the supplied aggregation mode.
     * @return A new group containing the target and projectile.
     * @note Collision preparation can modify the target. Replace it with the returned stage after
     * finishing current output.
     */
    Ball_group add_projectile(const simType);
    /**
     * @brief Appends a source aggregate at the current particle cursor.
     * @param[in] src Source with consistent particle and pair storage.
     * @param[in] includeRadius Refresh the aggregate radius if this call fills the destination.
     * @pre Reserve the full destination size and provide JKR arrays on both sides when the destination
     * uses JKR.
     * @details Internal pairs retain their history. New cross pairs receive geometric separations and
     * zero JKR placeholders. Group labels are copied as supplied. Rebuild derived contact and welded
     * state before stepping.
     * @throws std::out_of_range If the source exceeds the remaining capacity.
     * @throws std::invalid_argument On a nonempty self-merge.
     * @throws std::logic_error For missing or inconsistent storage.
     * @see @ref decco_storage_guide
     */
    void merge_ball_group(const Ball_group& src,const bool includeRadius=true);
    /**
     * @brief Releases host arrays, welded vectors, legacy writer and pending buffers.
     * @post Storage counts and diagnostic accumulators are zero. The object can be allocated again.
     * Calling cleanup repeatedly is safe.
     * @warning Pending output is discarded. Configuration flags can remain set after release.
     */
    void freeMemory();
    /**
     * @brief Checks a directory for legacy simulation output.
     * @param[in] folder Directory to inspect.
     * @param[in] restart Select relaxation filenames when true. The implementation names this flag
     * relax.
     * @retval 0 No matching stage was found.
     * @retval 1 A matching trajectory was found.
     * @retval 2 A timing file indicates completion.
     */
    int check_restart(std::string folder,bool restart=false);
    #ifdef HDF5_ENABLE
        /**
         * @brief Loads legacy HDF5 particle state.
         * @param[in] path Directory prefix.
         * @param[in] file Stage filename.
         */
        void loadDatafromH5(std::string path, std::string file);
    #endif
    /**
     * @brief Loads legacy CSV particle state.
     * @param[in] path Directory prefix.
     * @param[in] file Stage filename.
     */
    void loadDatafromCSV(std::string path, std::string file);
    /// @brief Returns legacy schedule and stiffness metadata as a string.
    std::string get_data_info();
    /**
     * @brief Restores settings from legacy stage metadata.
     * @param[in] metadata Serialized simulation settings.
     */
    void parse_meta_data(std::string metadata);

    /// @brief Returns the configured maximum OpenMP thread count.
    int get_num_threads();


    //JKR stuff
    /**
     * @brief Fills the allocated JKR particle arrays with one material.
     * @param[in] mat_enum Material shared by the particles.
     */
    void JKRpropertiesInit(const materials mat_enum); //initalize elastic properties for all balls ONLY FOR SINGLE MATERIAL AT THE MOMENT
    /// @brief Computes reduced contact properties for all pairs using initialized materials and radii.
    void JKRreducedInit();    //initalize elastic properties for all pairs
    /**
     * @brief Integrates one CPU step with adhesive contacts.
     * @param[in] step Diagnostic step index.
     * @param[in] write_step Enable recording diagnostics.
     * @pre JKR material, pair and orientation state has been initialized.
     */
    void sim_one_step_JKR(int step,bool write_step);
    /// @brief Initializes adhesive interaction forces and contact history.
    void init_conditions_JKR();
    /**
     * @brief Adds JKR storage to a matching base allocation.
     * @param[in] nBalls Particle count of the base arrays.
     * @details Allocates one orientation and material record per particle, one set of reduced values
     * per pair and two contact directions per pair. Repeating the call preserves existing history.
     * @throws std::logic_error If base storage is absent or inconsistent.
     */
    void allocate_group_JKR(const int nBalls);

    
    /// @brief Reports whether the selected mode is BPCA, BCCA or BAPA.
    bool isAggregation();
    /**
     * @brief Allocates base particle arrays and packed distance history.
     * @param[in] nBalls Nonnegative number of particle slots.
     * @details Equal-size reallocation preserves values. Set the weld flag and group count before
     * first allocation if rigid storage is needed. The count constructor separately assigns unit
     * particle properties.
     * @throws std::invalid_argument For a negative count.
     * @throws std::length_error If twice the pair count exceeds signed index capacity.
     * @throws std::logic_error When resizing an existing allocation without release.
     */
    void allocate_group(const int nBalls);
    /**
     * @brief Resizes the welded state for the current particle count.
     * @param[in] num_groups Number of rigid groups.
     * @throws std::invalid_argument For a negative group count.
     * @see init_weld_vectors()
     */
    void allocate_weld_group(const int num_groups);
    /// @brief Initializes non-JKR forces and pair separations.
    void init_conditions();
    /**
     * @brief Loads the intrinsic particle constants for a stage.
     * @param[in] path Directory prefix.
     * @param[in] filename Input stage filename.
     */
    void loadConsts(const std::string& path, const std::string& filename);
    /**
     * @brief Generates a particle field using the configured size distribution.
     * @param[in] nBalls Requested particle count.
     */
    void generate_ball_field(const int nBalls);
    /**
     * @brief Loads a simulation stage from storage.
     * @param[in] path Directory prefix.
     * @param[in] filename Input trajectory filename.
     * @param[in] verbose Enable loading diagnostics.
     */
    void loadSim(const std::string& path, const std::string& filename,const bool verbose = true);
    /// @brief Initializes sphere inertia, spins and positions, then resolves overlaps.
    void sphereInit();
    /**
     * @brief Repositions overlapping particles using the configured retry policy.
     * @param[in] nBalls Number of particles to place.
     */
    void placeBalls(const int nBalls);
    /// @brief Assigns constant or sampled radii to the allocated particles.
    void setRadii();
    /**
     * @brief Sets every particle to the same group label.
     * @param[in] group_num Label to assign. Resize welded storage separately when needed.
     */
    void setGroup(int group_num);
    /// @brief Computes individual masses from radii and material densities. Call getMass() to update the total.
    void setMass();
    /**
     * @brief Updates timestep and stiffness parameters for the active force model.
     * @param[in] velocity Reference speed [cm/s] for the spring model.
     */
    void updateDTK(const double& velocity);
    /**
     * @brief Centers a multi-particle aggregate and initializes its forces.
     * @param[in] add_prefix Controls generation of the output name prefix.
     */
    void simInit_cond_and_center(bool add_prefix);
    /**
     * @brief Loads and configures a two-aggregate collision.
     * @param[in] path Job directory.
     * @param[in] projectileName Projectile input identifier.
     * @param[in] targetName Target input identifier.
     */
    void sim_init_two_cluster(const std::string& path,const std::string& projectileName,const std::string& targetName);
    /**
     * @brief Waits for the projectile completion marker.
     * @param[in] projectile_folder Source directory prefix.
     * @param[in] index Particle count in the stage filename.
     * @param[in] max_wait_time Time limit [s].
     */
    void verify_projectile(const std::string projectile_folder, const int index, const double max_wait_time);



private:
    /// @brief Releases owned host resources while leaving counter updates to the caller.
    void release_host_storage() noexcept;
    /// @brief Clears allocation, dimension, merge and pending output counters.
    void reset_storage_counts() noexcept;

};


    

/**
 * @brief Reads the JKR setting from the job configuration.
 * @param[in] folder Directory containing input.json.
 * @return True for an enabled JKR string setting.
 */
bool get_JKR(const std::string folder);


#endif
