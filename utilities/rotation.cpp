/**
 * @file rotation.cpp
 * @brief Composes orientations and advances them using a body-frame exponential increment.
 * @details A body-frame angular velocity produces a right-hand factor in the quaternion product.
 * The zero-speed limit avoids division by zero. Compound multiplication puts its argument on the
 * left, so it would change the update order here.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#include "rotation.hpp"
#include <cmath>

rotation::rotation()
{
    w = 1.0;
    x = y = z = 0;
}
rotation::rotation(const rotation& q)
{
    w = q.w;
    x = q.x;
    y = q.y;
    z = q.z;
}
rotation::rotation(const double scalar, const vec3& vector)
{
    w = scalar;
    x = vector.x;
    y = vector.y;
    z = vector.z;
}
rotation& rotation::operator=(const rotation& q)
{
    w = q.w;
    x = q.x;
    y = q.y;
    z = q.z;
    return *this;
}

rotation rotation::operator*(const rotation& q) const noexcept
{
    return rotation(
               w * q.w - x * q.x - y * q.y - z * q.z,
               w * q.x + x * q.w + y * q.z - z * q.y,
               w * q.y - x * q.z + y * q.w + z * q.x,
               w * q.z + x * q.y - y * q.x + z * q.w)
        .normalized();
}
rotation& rotation::operator*=(const rotation& q)
{
    *this = q * (*this);
    return *this;
}

bool rotation::operator==(const rotation& q) const noexcept
{
    return ((w == q.w) && (x == q.x) && (y == q.y) && (z == q.z));
}
bool rotation::operator!=(const rotation& q) const noexcept { return !(*this == q); }

vec3 rotation::get_vec() const noexcept {return vec3(x,y,z);}
double rotation::get_scalar() const noexcept {return w;}

rotation rotation::conj() const noexcept { return rotation(w, -x, -y, -z); }

void rotation::exponential_integrate(const vec3 w_body, const double dt)
{
    const double wb = w_body.norm();
    const double half = 0.5 * wb * dt;
    double s_over = (wb > 0.0) ? std::sin(half) / wb : 0.5 * dt;   // small-angle safe
    const vec3  dqv = s_over * w_body;
    const double dq0 = std::cos(half);

    // Apply the body-frame increment on the right.
    const vec3 qv = {x,y,z};
    const double q0 = w;

    w = q0*dq0 - qv.dot(dqv);
    const vec3 newv = q0*dqv + dq0*qv + qv.cross(dqv);
    x = newv.x;
    y = newv.y;
    z = newv.z;

    *this = this->normalized();
}

rotation::rotation(const double neww, const double newx, const double newy, const double newz)
{
    w = neww;
    x = newx;
    y = newy;
    z = newz;
}

rotation rotation::operator/(const double scalar) const
{
    return rotation(w / scalar, x / scalar, y / scalar, z / scalar);
}
rotation rotation::operator/=(const double scalar)
{
    w /= scalar;
    x /= scalar;
    y /= scalar;
    z /= scalar;
    return *this;
}

rotation rotation::normalized() const { return *this / std::sqrt(w * w + x * x + y * y + z * z); }

vec3 rotation::rotate_vector(const vec3& v) const
{
    // Form both products explicitly. operator* normalizes and would lose the vector magnitude.
    const rotation p(
        v.x * x + v.y * y + v.z * z,
        v.x * w - v.y * z + v.z * y,
        v.x * z + v.y * w - v.z * x,
        -v.x * y + v.y * x + v.z * w);
    const rotation product(
        w * p.w - x * p.x - y * p.y - z * p.z,
        w * p.x + x * p.w + y * p.z - z * p.y,
        w * p.y - x * p.z + y * p.w + z * p.x,
        w * p.z + x * p.y - y * p.x + z * p.w);
    return vec3(product.x, product.y, product.z);
}

vec3 rotation::localToWorld(const vec3& vecLocal) const noexcept
{
    const vec3 v = get_vec();
    const double s = get_scalar();
    const vec3 t = 2.0 * v.cross(vecLocal);
    return vecLocal + s * t + v.cross(t);
}

vec3 rotation::worldToLocal(const vec3& vecWorld) const noexcept
{
    return conj().localToWorld(vecWorld);
}
