/**
 * @defgroup decco_data DECCO data I/O
 * @brief Reads and writes the saved states of one growth or relaxation stage.
 * @details Start with decco::io::open_trajectory() or decco::io::create_trajectory().
 * See @ref decco_data_guide for the implementation flow and @ref decco_formats for file layouts,
 * frame indexing and restart boundaries.
 */

/**
 * @file data_io.hpp
 * @brief Shared stage data, validation and trajectory factories.
 * @details A stage fixes the particle count and ID order. Reader and Writer check those invariants
 * at the public boundary. Private virtual methods translate between the shared records and the
 * selected storage layout.
 * @see @ref decco_data_guide
 * @ingroup decco_data
 */

#pragma once

#include <array>
#include <string>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <memory>
#include <stdexcept>
#include <vector>

/**
 * @brief Exposes a common particle and frame representation across storage backends.
 * @ingroup decco_data
 */
namespace decco::io {

/// @brief Selects the storage medium. HDF5 requires HDF5_ENABLE.
enum class Format { csv, hdf5 };
/// @brief Selects legacy packed records or v2 records with explicit step and time.
enum class Schema { legacy, v2 };

/// @brief Describes one stage with a fixed positive particle count.
struct Layout {
    Format format; ///< CSV or HDF5 storage.
    Schema schema; ///< Record layout.
    std::size_t particle_count; ///< Number of particles in every frame.
};

/// @brief Cartesian components in x, y, z order, with units set by the field.
using Vector3 = std::array<double, 3>;
/// @brief Integration step within a stage. Saves can skip steps.
using Step = std::uint64_t;

/// @brief Stores intrinsic properties of one particle for the entire stage.
struct ParticleConstants {
    std::size_t particle_id; ///< Zero-based particle index within this stage.
    double radius, ///< Radius [cm].
           mass, ///< Mass [g].
           moment_of_inertia; ///< Moment of inertia [g cm²].
};

/// @brief Stores a particle in the simulation coordinate system at one save.
struct ParticleState {
    std::size_t particle_id; ///< Zero-based particle index within this stage.
    int group_id; ///< Group label at this save, stored as bound in legacy records.
    Vector3 position, ///< Center position [cm].
            velocity, ///< Linear velocity [cm/s].
            angular_velocity; ///< Spin [rad/s].
};

/// @brief Stores system energies and momentum magnitudes for one save.
struct Energy {
    double potential, ///< Potential energy [erg].
           kinetic, ///< Kinetic energy [erg].
           total; ///< Total energy [erg].
    double momentum_magnitude, ///< Linear momentum magnitude [g cm/s].
           angular_momentum_magnitude; ///< Angular momentum magnitude [g cm²/s].
};

/// @brief Lists intrinsic properties in ascending particle ID order.
using Constants = std::vector<ParticleConstants>;

/// @brief Owns one snapshot. Legacy time comes from the optional energy record.
struct Frame {
    std::optional<Step> step; ///< Stage step, absent in legacy input.
    std::optional<double> time; ///< Elapsed stage time [s].
    std::vector<ParticleState> particles; ///< One row per particle in ID order.
    std::optional<Energy> energy; ///< Absent when no diagnostics were saved for this frame.
};

/// @brief Checks invariants shared by the storage backends.
namespace detail {
/**
 * @brief Checks for a nonempty table with IDs from zero through the last particle.
 * @tparam Rows Indexable constants or state container.
 * @param[in] layout Expected stage dimensions.
 * @param[in] rows Particle records to check.
 * @throws std::invalid_argument If the count or ordering differs.
 */
template<class Rows>
void validate_rows(const Layout& layout, const Rows& rows)
{
    if (rows.empty() || rows.size() != layout.particle_count)
        throw std::invalid_argument("Unexpected particle count");
    for (std::size_t i = 0; i < rows.size(); ++i)
        if (rows[i].particle_id != i)
            throw std::invalid_argument("Expected particle IDs in order from zero");
}

/// @brief Checks particle ordering, finite time when supplied and the v2 clock requirements.
inline void validate_frame(const Layout& layout, const Frame& frame)
{
    validate_rows(layout, frame.particles);
    if (layout.schema == Schema::v2 && (!frame.step || !frame.time))
        throw std::invalid_argument("v2 requires step and time");
    if (frame.time && !std::isfinite(*frame.time))
        throw std::invalid_argument("Invalid simulation time");
}
} // namespace detail

/// @brief Provides indexed access to one stage. Returned values outlive the reader.
class Reader {
public:
    /// @brief Releases backend resources.
    virtual ~Reader() = default;
    /// @brief Returns the detected storage format, schema and particle count.
    virtual Layout layout() const = 0;
    /// @brief Returns the number of saved snapshots, excluding known unused capacity.
    virtual std::size_t frame_count() const = 0;

    /**
     * @brief Reads and validates intrinsic properties.
     * @return A copy of the stage particle table in ID order.
     */
    Constants read_constants() const
    {
        auto rows = load_constants();
        detail::validate_rows(layout(), rows);
        return rows;
    }

    /**
     * @brief Reads a saved snapshot by ordinal.
     * @param[in] index Zero-based save index. For steps 0, 100 and 173, index 2 selects step 173.
     * @return The validated snapshot with available clock and energy fields.
     * @throws std::out_of_range If the index reaches or exceeds frame_count().
     */
    Frame read_frame(std::size_t index) const
    {
        if (index >= frame_count()) throw std::out_of_range("No such saved frame");
        auto frame = load_frame(index);
        detail::validate_frame(layout(), frame);
        return frame;
    }

    /**
     * @brief Reads the final saved snapshot.
     * @return The snapshot at frame_count() minus one.
     * @throws std::out_of_range If the stage has no saves.
     */
    Frame read_last_frame() const
    {
        const auto count = frame_count();
        if (!count) throw std::out_of_range("No complete frames");
        return read_frame(count - 1);
    }

private:
    /// @brief Fetches the backend particle table before common validation.
    virtual Constants load_constants() const = 0;
    /**
     * @brief Fetches a snapshot before common validation.
     * @param[in] index Validated save ordinal.
     * @return Decoded frame.
     */
    virtual Frame load_frame(std::size_t index) const = 0;
};

/// @brief Writes one stage. Write constants once, append snapshots in order and flush before publishing a restart.
class Writer {
public:
    /// @brief Releases backend resources. Call flush() explicitly to observe write errors.
    virtual ~Writer() = default;
    /// @brief Disallows copying the output stream and its save counters.
    Writer(const Writer&) = delete;
    /// @brief Disallows replacing an active writer by copy assignment.
    Writer& operator=(const Writer&) = delete;
    /// @brief Returns the fixed layout selected at creation.
    Layout layout() const { return layout_; }

    /// @brief Counts successful appends including the retained prefix after resume.
    std::size_t frames_written() const { return frames_; }
    /// @brief Returns the v2 trajectory path or an empty string for legacy writers.
    virtual std::string output_path() const { return {}; }

    /**
     * @brief Initializes the stage particle table.
     * @param[in] rows One record per particle in zero-based ID order.
     * @throws std::logic_error If constants are already present, including after resume.
     */
    void write_constants(const Constants& rows)
    {
        if (initialized_) throw std::logic_error("Constants already written");
        detail::validate_rows(layout_, rows);
        store_constants(rows);
        initialized_ = true;
    }

    /**
     * @brief Appends one complete snapshot.
     * @param[in] frame Particle rows and any associated clock and diagnostics.
     * @pre Call write_constants() first on a fresh writer.
     * @details Supplied steps must strictly increase. V2 requires step and finite time [s].
     * Legacy requires time and energy together on every save or neither throughout.
     * @throws std::invalid_argument If the row count, IDs or clock violate these rules.
     */
    void append_frame(const Frame& frame)
    {
        if (!initialized_) throw std::logic_error("Write constants first");
        detail::validate_frame(layout_, frame);
        if (last_step_ && frame.step && *frame.step <= *last_step_)
            throw std::invalid_argument("Saved steps must increase");
        store_frame(frame);
        ++frames_;
        if (frame.step) last_step_ = frame.step;
    }

    /// @brief Flushes pending backend output. This operation alone does not publish a restart.
    virtual void flush() = 0;

protected:
    /**
     * @brief Starts a fresh stage.
     * @param[in] layout Target storage and particle count.
     */
    explicit Writer(Layout layout) : layout_(layout) {}
    /**
     * @brief Continues a stage with existing constants.
     * @param[in] layout Validated layout.
     * @param[in] completed_step Last retained integration step.
     * @param[in] frames Number of retained saves.
     */
    Writer(Layout layout, Step completed_step, std::size_t frames = 0)
        : layout_(layout), initialized_(true), last_step_(completed_step), frames_(frames) {}

private:
    /// @brief Persists the validated particle table.
    virtual void store_constants(const Constants&) = 0;
    /// @brief Persists a validated snapshot using the selected schema.
    virtual void store_frame(const Frame&) = 0;
    Layout layout_; ///< Stage configuration.
    bool initialized_ = false; ///< True once constants are available.
    std::optional<Step> last_step_; ///< Most recent explicitly supplied step.
    std::size_t frames_ = 0; ///< Number of accepted saves.
};

/**
 * @brief Classifies a trajectory by CSV suffix or presence of the HDF5 schema_version link.
 * @param[in] path Primary trajectory path.
 * @return Candidate schema. Opening the reader checks the v2 HDF5 version value.
 * @throws std::invalid_argument For an unrecognized suffix or extension.
 */
Schema detect_schema(const std::string& path);
/**
 * @brief Opens an existing trajectory with automatic backend selection.
 * @param[in] path Primary CSV or HDF5 file. Keep CSV companions beside it.
 * @return An owning reader. Keep the files unchanged while reading.
 * @see @ref decco_formats
 */
std::unique_ptr<Reader> open_trajectory(const std::string& path);

/**
 * @brief Builds the conventional primary filename without accessing the filesystem.
 * @param[in] layout Stage layout.
 * @param[in] relaxation Inserts RELAX immediately after the underscore when true.
 * @return Basename including the particle count and extension.
 */
std::string trajectory_name(Layout layout, bool relaxation = false);
/**
 * @brief Creates a fresh writer with default storage options.
 * @param[in] path Unused primary path in an existing directory.
 * @param[in] layout Target schema, matching storage format and positive particle count.
 * @return An owning writer awaiting constants. HDF5 datasets are extensible by default.
 * @see create_legacy() for optional HDF5 metadata and capacity.
 * @see trajectory_name()
 */
std::unique_ptr<Writer> create_trajectory(const std::string& path, Layout layout);

} // namespace decco::io
