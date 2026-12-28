/**
 * @file rotation.hpp
 * @brief Scalar-first quaternions for rigid-body orientation.
 * @details Use a unit quaternion to carry orientation between a body frame and the simulation
 * frame. Convert world angular velocity to body components before advancing orientation. Collider
 * supplies the integration interval.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#pragma once

#include "vec3.hpp"
#include <ostream>

/**
 * @brief Maps body coordinates into world coordinates with a unit quaternion.
 * @details Components appear in @f$(w,x,y,z)@f$ order in memory and restart records.
 * The component constructor accepts raw values. Callers supply normalized orientations for frame transforms.
 * @see localToWorld(), worldToLocal()
 * @ingroup decco_utilities
 */
class rotation
{
public:
    /// @brief Constructs the identity orientation.
    rotation();
    /// @brief Copies the four components.
    rotation(const rotation& q);
    /// @brief Stores the scalar and vector parts without normalizing.
    rotation(const double scalar, const vec3& vector);
    /// @brief Copies the components and returns this object.
    rotation& operator=(const rotation& q);
    /**
     * @brief Composes two orientations and normalizes the result.
     * @param[in] q Right operand, applied first to a body vector.
     * @return Normalized Hamilton product of this quaternion and @p q.
     * @pre Both operands are nonzero.
     */
    rotation operator*(const rotation& q) const noexcept;
    /**
     * @brief Applies a rotation on the left.
     * @param[in] q Increment applied in world coordinates.
     * @return Reference to the updated orientation.
     * @note For initial orientation @f$p@f$, the result is @f$q p@f$. Body-frame integration uses the opposite order.
     * @see exponential_integrate()
     */
    rotation& operator*=(const rotation& q);
    /// @brief Compares the four components exactly. Opposite signs compare unequal.
    bool operator==(const rotation& q) const noexcept;
    /// @brief Reports whether any component differs.
    bool operator!=(const rotation& q) const noexcept;
    /// @brief Returns the conjugate, which inverts a unit quaternion.
    rotation conj() const noexcept;
    /**
     * @brief Evaluates the full quaternion product for a vector.
     * @param[in] v Input vector.
     * @return Vector part of @f$q(0,\mathbf{v})q^*@f$.
     * @note A non-unit quaternion also scales the vector by @f$\Vert q\Vert^2@f$.
     */
    vec3 rotate_vector(const vec3& v) const;
    /**
     * @brief Transforms a vector from world to body coordinates.
     * @param[in] vecWorld Vector in the world frame.
     * @pre The quaternion has unit norm.
     * @return Components in the body frame, with unchanged units and magnitude.
     */
    vec3 worldToLocal(const vec3& vecWorld) const noexcept;
    /**
     * @brief Transforms a vector from body to world coordinates.
     * @param[in] vecLocal Vector in the body frame.
     * @pre The quaternion has unit norm.
     * @return Components in the world frame, with unchanged units and magnitude.
     */
    vec3 localToWorld(const vec3& vecLocal) const noexcept;
    /**
     * @brief Advances orientation using the half-step body angular velocity.
     * @details With @f$\theta=\Vert\omega\Vert\Delta t@f$, right multiplication gives
     * @f$q_{n+1}=q_n(\cos(\theta/2),\hat{\omega}\sin(\theta/2))@f$ before normalization.
     * Zero angular velocity gives the identity increment.
     * @param[in] w_body Body-frame angular velocity at the midpoint [rad/s].
     * @param[in] dt Time increment [s].
     * @pre The starting orientation is a unit quaternion.
     * @post The updated orientation is normalized.
     */
    void exponential_integrate(const vec3 w_body, const double dt);
    /// @brief Returns the vector part in x, y, z order.
    vec3 get_vec() const noexcept;
    /// @brief Returns the scalar part w.
    double get_scalar() const noexcept;

    double w; ///< Scalar part.
    double x; ///< x component of the vector part.
    double y; ///< y component of the vector part.
    double z; ///< z component of the vector part.
private:

    /// @brief Builds a quaternion from four raw components.
    rotation(const double neww, const double newx, const double newy, const double newz);
    /// @brief Divides all four components by a nonzero scalar.
    rotation operator/(const double scalar) const;
    /// @brief Divides in place and returns the updated value.
    rotation operator/=(const double scalar);
    /// @brief Returns a unit quaternion for a nonzero input.
    rotation normalized() const;
};

/// @brief Writes w, x, y and z as comma-separated values.
inline std::ostream&
operator<<(std::ostream& s, const rotation& r)
{
    return s << r.w << ',' << r.x << ',' << r.y << ',' << r.z;
}
