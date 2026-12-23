#pragma once

#include "../utilities/vec3.hpp"
#include "../utilities/matrix3.hpp"
#include "../utilities/rotation.hpp"
#include <cstddef>
#include <vector>

/// Owns the translational, rotational, and inertial state of welded groups.
/// All vectors are indexed by group except offset_body, indexed by monomer.
/// Positions, velocities, and accelerations are in the world frame. Offsets
/// and inertia tensors are in the body frame; q maps body to world coordinates.
/// Copying this value copies its vectors independently of the source.
struct RigidBodyState
{
    std::vector<vec3> aacc;
    std::vector<vec3> acc;
    std::vector<vec3> pos;
    std::vector<vec3> velh;
    std::vector<vec3> vel;
    std::vector<rotation> q;
    std::vector<vec3> wh;
    std::vector<vec3> w;
    std::vector<double> mass;
    std::vector<vec3> offset_body;
    std::vector<mat3> moi_body;
    std::vector<mat3> moi_inv_body;

    /// Resize storage, retaining existing entries as std::vector::resize does.
    /// This does not initialize physical masses, offsets, or inertia tensors.
    void resize(std::size_t num_groups, std::size_t num_particles);
    /// Empty all vectors and release their storage.
    void release();
    /// Advance group positions/orientations and reset group accelerations.
    /// Callers must recompute accelerations before full_step().
    void half_step(double dt);
    /// Complete group velocity updates using the recomputed accelerations.
    void full_step(double dt);
    /// Return spin angular momentum about this group's center of mass.
    vec3 angular_momentum(std::size_t g) const;
};
