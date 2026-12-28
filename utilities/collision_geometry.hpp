/**
 * @file collision_geometry.hpp
 * @brief Collision geometry and conversions between DECCO and linalg vectors.
 * @details Collision setup chooses an offset in the plane normal to the approach velocity. These
 * functions construct that plane and test a candidate path. Collider owns the search, particle
 * radii and final translation.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#pragma once

#include "vec3.hpp"
#include "linalg.hpp"

/// @brief Collision geometry and conversions between DECCO and linalg vectors.
/// @ingroup decco_utilities
namespace geometry {

/// @brief Copies x, y and z into a linalg vector without rescaling.
linalg::aliases::double3 to_double3(const vec3& v);
/// @brief Copies x, y and z into a DECCO vector without rescaling.
vec3 to_vec3(const linalg::aliases::double3& v);

/**
 * @brief Tests an infinite straight trajectory for intersection with a sphere.
 * @details For unit direction @f$\mathbf{u}@f$ and displacement @f$\mathbf{d}@f$ from the center to the starting point,
 * the discriminant is @f$(\mathbf{u}\cdot\mathbf{d})^2-(\mathbf{d}\cdot\mathbf{d}-R^2)@f$.
 * @param[in] position Starting point [cm].
 * @param[in] velocity Trajectory velocity [cm/s]. Only its direction matters.
 * @param[in] center Sphere center [cm].
 * @param[in] radius Sphere radius [cm].
 * @pre Velocity has nonzero norm and radius is nonnegative.
 * @retval true The line crosses or touches the sphere, including behind the starting point.
 * @retval false The line misses the sphere.
 */
bool line_sphere_intersect(const vec3& position, const vec3& velocity,
                           const vec3& center, double radius);

/**
 * @brief Builds the local basis used to place a projectile.
 * @details The first axis follows @p x. The second follows @f$\hat{x}\times\hat{Z}@f$ with global vertical @f$\hat{Z}@f$.
 * The third follows @f$\hat{y}\times\hat{x}@f$. This order fixes the signs of impact offsets.
 * @param[in] x Projectile direction or center-of-mass velocity [cm/s].
 * @return Three unit axes stored as columns of a linalg matrix.
 * @pre The direction is nonzero and not parallel to the global z-axis.
 * @warning A vanishing cross product leads to division by zero during normalization.
 * @see perpendicular_shift()
 */
linalg::aliases::double3x3 local_coordinates(const linalg::aliases::double3& x);

/**
 * @brief Resolves an impact offset into world coordinates.
 * @param[in] basis Local axes from local_coordinates().
 * @param[in] y Offset along the second axis [cm].
 * @param[in] z Offset along the third axis [cm].
 * @return World displacement @f$y\hat{y}+z\hat{z}@f$ [cm].
 */
vec3 perpendicular_shift(const linalg::aliases::double3x3& basis, double y, double z);

} // namespace geometry
