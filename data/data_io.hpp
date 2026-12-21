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

namespace decco::io {

enum class Format { csv, hdf5 };
enum class Schema { legacy, v2 };

struct Layout {
    Format format;
    Schema schema;
    std::size_t particle_count;
};

using Vector3 = std::array<double, 3>;
using Step = std::uint64_t;

struct ParticleConstants {
    std::size_t particle_id;
    double radius, mass, moment_of_inertia;
};

struct ParticleState {
    std::size_t particle_id;
    int group_id;
    Vector3 position, velocity, angular_velocity;
};

struct Energy {
    double potential, kinetic, total;
    double momentum_magnitude, angular_momentum_magnitude;
};

using Constants = std::vector<ParticleConstants>;

struct Frame {
    // Legacy trajectories may lack a step or a companion energy record.
    std::optional<Step> step;
    std::optional<double> time;
    std::vector<ParticleState> particles;
    std::optional<Energy> energy;
};

namespace detail {
// One file set per growth stage. Row i identifies the same particle throughout.
template<class Rows>
void validate_rows(const Layout& layout, const Rows& rows)
{
    if (rows.empty() || rows.size() != layout.particle_count)
        throw std::invalid_argument("Unexpected particle count");
    for (std::size_t i = 0; i < rows.size(); ++i)
        if (rows[i].particle_id != i)
            throw std::invalid_argument("Expected particle IDs in order from zero");
}

inline void validate_frame(const Layout& layout, const Frame& frame)
{
    validate_rows(layout, frame.particles);
    if (layout.schema == Schema::v2 && (!frame.step || !frame.time))
        throw std::invalid_argument("v2 requires step and time");
    if (frame.time && !std::isfinite(*frame.time))
        throw std::invalid_argument("Invalid simulation time");
}
} // namespace detail

// Backends throw on I/O failure. Only complete saves count toward frame_count.
class Reader {
public:
    virtual ~Reader() = default;
    virtual Layout layout() const = 0;
    virtual std::size_t frame_count() const = 0;

    Constants read_constants() const
    {
        auto rows = load_constants();
        detail::validate_rows(layout(), rows);
        return rows;
    }

    // Index is the zero-based save ordinal, independent of the integration step.
    Frame read_frame(std::size_t index) const
    {
        if (index >= frame_count()) throw std::out_of_range("No such saved frame");
        auto frame = load_frame(index);
        detail::validate_frame(layout(), frame);
        return frame;
    }

    Frame read_last_frame() const
    {
        const auto count = frame_count();
        if (!count) throw std::out_of_range("No complete frames");
        return read_frame(count - 1);
    }

private:
    virtual Constants load_constants() const = 0;
    virtual Frame load_frame(std::size_t index) const = 0;
};

class Writer {
public:
    virtual ~Writer() = default;
    Writer(const Writer&) = delete;
    Writer& operator=(const Writer&) = delete;
    Layout layout() const { return layout_; }

    std::size_t frames_written() const { return frames_; }
    virtual std::string output_path() const { return {}; }

    void write_constants(const Constants& rows)
    {
        if (initialized_) throw std::logic_error("Constants already written");
        detail::validate_rows(layout_, rows);
        store_constants(rows);
        initialized_ = true;
    }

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

    // Flush trajectory data before publishing a matching restart file.
    virtual void flush() = 0;

protected:
    explicit Writer(Layout layout) : layout_(layout) {}
    // For reopening a file after validating its constants and last complete save.
    Writer(Layout layout, Step completed_step, std::size_t frames = 0)
        : layout_(layout), initialized_(true), last_step_(completed_step), frames_(frames) {}

private:
    virtual void store_constants(const Constants&) = 0;
    virtual void store_frame(const Frame&) = 0;
    Layout layout_;
    bool initialized_ = false;
    std::optional<Step> last_step_;
    std::size_t frames_ = 0;
};

// CSV names identify the schema. HDF5 stores the version in the file.
Schema detect_schema(const std::string& path);
std::unique_ptr<Reader> open_trajectory(const std::string& path);

// Standard stage basename and fresh writer with default storage options.
// Use the backend factories directly for fixed capacity or legacy metadata.
std::string trajectory_name(Layout layout, bool relaxation = false);
std::unique_ptr<Writer> create_trajectory(const std::string& path, Layout layout);

} // namespace decco::io
