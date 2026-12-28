/**
 * @file vec3.cpp
 * @brief Implements component arithmetic, normalization and right-handed axis rotations.
 * @details The same component operations serve host code and selected OpenACC routines. Keep
 * arithmetic used on the device independent of host diagnostics. The checked normalization path
 * can terminate the job.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */


#include <cmath>
#include <iostream>
#include <cassert>
#include <sstream>
#include "vec3.hpp"
#include "MPI_utilities.hpp"


#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3::vec3()
    : x(0)
    , y(0)
    , z(0)
{
}

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3::vec3(const double newx, const double newy, const double newz)
    : x(newx)
    , y(newy)
    , z(newz)
{
}

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3 vec3::operator-() const { return vec3(-x, -y, -z); }

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3 vec3::operator+(const vec3& v) const { return vec3(x + v.x, y + v.y, z + v.z); }

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3 vec3::operator+=(const vec3& v)

{
    x += v.x;
    y += v.y;
    z += v.z;
    return *this;
}

vec3 vec3::operator+=(const double v)
{
    x += v;
    y += v;
    z += v;
    return *this;
}

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3 vec3::operator-(const vec3& v) const { return vec3(x - v.x, y - v.y, z - v.z); }

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3 vec3::operator-=(const vec3& v)

{
    x -= v.x;
    y -= v.y;
    z -= v.z;
    return *this;
}

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3 vec3::operator*(const double scalar) const { return vec3(scalar * x, scalar * y, scalar * z); }

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3 vec3::operator*=(const double scalar)

{
    x *= scalar;
    y *= scalar;
    z *= scalar;
    return *this;
}

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3 vec3::operator/(const double scalar) const { return vec3(x / scalar, y / scalar, z / scalar); }

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3 vec3::operator/=(const double scalar)
{
    x /= scalar;
    y /= scalar;
    z /= scalar;
    return *this;
}

// bool operator==(const vec3& v) const
//{
//	return ((x == v.x) && (y == v.y) &&
//		(z == v.z));
//}
// bool operator!=(const vec3& v) const
//{
//	return !(*this == v);
//}

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
double& vec3::operator[](const int i)
{
    switch (i) {
    case 0:
        return x;
    case 1:
        return y;
    case 2:
        return z;
    }
    assert(0);
}
#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
double vec3::operator[](const int i) const
{
    switch (i) {
    case 0:
        return x;
    case 1:
        return y;
    case 2:
        return z;
    }
    assert(0);
}

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
[[nodiscard]] double vec3::dot(const vec3& v) const { return x * v.x + y * v.y + z * v.z; }
#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
[[nodiscard]] vec3 vec3::cross(const vec3& v) const
{
    return vec3(y * v.z - z * v.y, z * v.x - x * v.z, x * v.y - y * v.x);
}
#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
double vec3::norm() const { return sqrt(x * x + y * y + z * z); }
#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
double vec3::normsquared() const { return x * x + y * y + z * z; }
#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3 vec3::normalized() const { return *this / this->norm(); }


#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3 vec3::normalized_safe() const
{
    const double n = this->norm();
    if (n < 1e-13) {
        std::cerr << "dividing by zero in unit vector calculation!!!!!!!!!!!!!!\n";
        MPIsafe_exit(-1);
    }
    return *this / n;
}

void vec3::print() const { std::cout << x << ',' << y << ',' << z << "\n"; }

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
[[nodiscard]] vec3 vec3::rot(char axis, double angle) const
{
    double rotx[3][3] = {{1, 0, 0}, {0, cos(angle), -sin(angle)}, {0, sin(angle), cos(angle)}},
           roty[3][3] = {{cos(angle), 0, sin(angle)}, {0, 1, 0}, {-sin(angle), 0, cos(angle)}},
           rotz[3][3] = {{cos(angle), -sin(angle), 0}, {sin(angle), cos(angle), 0}, {0, 0, 1}};
    vec3 newVec;
    switch (axis) {
    case 'x':
        newVec[0] = rotx[0][0] * x + rotx[0][1] * y + rotx[0][2] * z;
        newVec[1] = rotx[1][0] * x + rotx[1][1] * y + rotx[1][2] * z;
        newVec[2] = rotx[2][0] * x + rotx[2][1] * y + rotx[2][2] * z;
        break;
    case 'y':
        newVec[0] = roty[0][0] * x + roty[0][1] * y + roty[0][2] * z;
        newVec[1] = roty[1][0] * x + roty[1][1] * y + roty[1][2] * z;
        newVec[2] = roty[2][0] * x + roty[2][1] * y + roty[2][2] * z;
        break;
    case 'z':
        newVec[0] = rotz[0][0] * x + rotz[0][1] * y + rotz[0][2] * z;
        newVec[1] = rotz[1][0] * x + rotz[1][1] * y + rotz[1][2] * z;
        newVec[2] = rotz[2][0] * x + rotz[2][1] * y + rotz[2][2] * z;
        break;
    default:
        std::cerr << "Must choose x, y, or z rotation axis.";
        break;
    }
    return newVec;
}

#ifdef GPU_ENABLE
    #pragma acc routine seq
#endif
vec3 vec3::arbitrary_orthogonal() const
{
    // The comparisons use signed components. The asymmetric ties select just one axis.
    bool b0 = (x < y) && (x < z);
    bool b1 = (y <= x) && (y < z);
    bool b2 = (z <= x) && (z <= y);

    return this->cross(vec3(int(b0), int(b1), int(b2)));
}
