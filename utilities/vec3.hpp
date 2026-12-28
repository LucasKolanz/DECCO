/**
 * @defgroup decco_utilities DECCO utilities
 * @brief Shared numerical, input, formatting and communication routines.
 * @details Start with vec3 and rotation for coordinate transforms. The geometry namespace
 * constructs collision offsets. The random_sampling namespace uses random_engine for
 * reproducible draws. Each header documents units and calling requirements.
 * @see @ref decco_utilities_guide
 * @par Selected dependencies
 * An arrow points from the caller to a utility it uses. A dashed edge marks a diagnostic path.
 * @dot
 * digraph dependencies {
 *   rankdir=LR; bgcolor="transparent"; nodesep=0.23; ranksep=0.45;
 *   node [shape=box, style="rounded,filled", fillcolor="#edf5fb", color="#416786", fontname="Helvetica", fontsize=11];
 *   edge [color="#425b73", arrowsize=0.65];
 *   random_sampling -> random_engine -> MPI_utilities;
 *   random_sampling -> vec3;
 *   geometry -> vec3;
 *   connectivity -> vec3;
 *   connectivity -> MPI_utilities [style=dashed];
 *   matrix3 -> formatting [style=dashed];
 *   matrix3 -> MPI_utilities [style=dashed];
 * }
 * @enddot
 */

/**
 * @file vec3.hpp
 * @brief Cartesian vectors for particle and rigid-body calculations.
 * @details Use this type for particle coordinates, forces and angular velocities. The caller
 * supplies the units and reference frame. A change of frame belongs at the point where the
 * physical quantity is known.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#pragma once

#ifndef VEC3_HPP
#define VEC3_HPP

#include <ostream>

/**
 * @brief Stores three Cartesian components as doubles.
 * @details Units and frame follow the physical quantity. For example, positions use [cm] and velocities use [cm/s].
 * Addition and subtraction require matching units and coordinate frames. Compound operators update the object and return a copy.
 * @ingroup decco_utilities
 */
class vec3
{
public:
    double x; ///< Cartesian x component.
    double y; ///< Cartesian y component.
    double z; ///< Cartesian z component.

    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Initializes all components to zero.
    vec3();

    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Sets x, y and z in that order.
    vec3(const double newx, const double newy, const double newz);

    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Reverses the vector.
    vec3 operator-() const ;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Returns the componentwise sum.
    vec3 operator+(const vec3& v) const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Adds the same scalar to all components in place.
    vec3 operator+=(const double v);
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Adds the corresponding components in place.
    vec3 operator+=(const vec3& v);
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Subtracts the corresponding components.
    vec3 operator-(const vec3& v) const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Subtracts the corresponding components in place.
    vec3 operator-=(const vec3& v);
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Scales all components by the supplied factor.
    vec3 operator*(const double scalar) const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Scales this vector in place.
    vec3 operator*=(const double scalar);
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Divides all components by a nonzero scalar.
    vec3 operator/(const double scalar) const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Divides in place by a nonzero scalar.
    vec3 operator/=(const double scalar);
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif

    /// @brief Returns a mutable component reference for index 0, 1 or 2.
    double& operator[](const int i);
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Returns x, y or z for index 0, 1 or 2, respectively.
    double operator[](const int i) const;

    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Returns the scalar product with the supplied vector.
    [[nodiscard]] double dot(const vec3& v) const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Returns the right-handed cross product with this vector as the first operand.
    [[nodiscard]] vec3 cross(const vec3& v) const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /// @brief Returns the Euclidean length in the component units.
    double norm() const;
    /// @brief Returns the sum of squared components.
    double normsquared() const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /**
     * @brief Returns a unit vector in the original direction.
     * @pre The vector has a nonzero norm.
     * @return A dimensionless copy divided by its norm.
     * @see normalized_safe()
     */
    vec3 normalized() const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif

    /**
     * @brief Checks the magnitude before normalization.
     * @return A dimensionless unit vector.
     * @warning Norms below @f$10^{-13}@f$ trigger MPIsafe_exit(). The threshold uses the current component units.
     */
    vec3 normalized_safe() const;
    /// @brief Writes comma-separated components and a newline to standard output.
    void print() const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    /**
     * @brief Rotates the vector about a Cartesian axis using the right-hand rule.
     * @param[in] axis Lowercase x, y or z.
     * @param[in] angle Signed rotation angle [rad].
     * @return A rotated copy, or a zero vector with a diagnostic for an invalid axis.
     */
    [[nodiscard]] vec3 rot(char axis, double angle) const;
    /**
     * @brief Crosses the vector with a coordinate axis selected by component comparisons.
     * @return An unnormalized perpendicular vector.
     * @warning The result can vanish if the chosen axis is parallel to the input.
     */
    vec3 arbitrary_orthogonal() const;
};

/// @brief Scales a vector by a real factor on the left.
inline vec3 operator*(const double s, const vec3& v) { return v * s; }
/// @brief Scales a vector by an integer factor on the left.
inline vec3 operator*(const int s,    const vec3& v) { return v * static_cast<double>(s); }

/// @brief Writes comma-separated x, y and z values without a newline.
inline std::ostream&
operator<<(std::ostream& s, const vec3& v)
{
    return s << v.x << ',' << v.y << ',' << v.z;
}

#endif
