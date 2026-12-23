#pragma once

#include "vec3.hpp"
#include <ostream>

// Scalar-first quaternion mapping body coordinates to world coordinates.
class rotation
{
public:
    rotation();
    rotation(const rotation& q);
    rotation(const double scalar, const vec3& vector);
    rotation& operator=(const rotation& q);
    rotation operator*(const rotation& q) const noexcept;
    // Left multiplication preserves the historical q * (*this) convention.
    rotation& operator*=(const rotation& q);
    bool operator==(const rotation& q) const noexcept;
    bool operator!=(const rotation& q) const noexcept;
    rotation conj() const noexcept;
    // Full q (0, v) conjugate(q) product. Non-unit q scales by its squared norm.
    vec3 rotate_vector(const vec3& v) const;
    // Frame transforms assume unit quaternions.
    vec3 worldToLocal(const vec3& vecWorld) const noexcept;
    vec3 localToWorld(const vec3& vecLocal) const noexcept;
    // Right multiply by the increment from half-step body-frame angular velocity.
    void exponential_integrate(const vec3 w_body, const double dt);
    vec3 get_vec() const noexcept;
    double get_scalar() const noexcept;

    double w;
    double x;
    double y;
    double z;
private:

    rotation(const double neww, const double newx, const double newy, const double newz);
    rotation operator/(const double scalar) const;
    rotation operator/=(const double scalar);
    rotation normalized() const;
};

inline std::ostream&
operator<<(std::ostream& s, const rotation& r)
{
    return s << r.w << ',' << r.x << ',' << r.y << ',' << r.z;
}

// Compatibility entry point for unit-quaternion rotation.
vec3 quatRotate(const rotation& q, const vec3& vec);
