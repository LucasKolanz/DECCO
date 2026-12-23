#pragma once

#ifndef VEC3_HPP
#define VEC3_HPP

#include <array>
#include <ostream>

class vec3
{
public:
    double x;
    double y;
    double z;

    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    vec3();

    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    vec3(const double newx, const double newy, const double newz);

    // vec3(const vec3& v) : x(v.x), y(v.y), z(v.z)
    //{
    //}

    // vec3& operator=(const vec3& v)
    //{
    //	x = v.x;
    //	y = v.y;
    //	z = v.z;
    //	return *this;
    //}

    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    vec3 operator-() const ;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    vec3 operator+(const vec3& v) const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    vec3 operator+=(const double v);
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    vec3 operator+=(const vec3& v);
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    vec3 operator-(const vec3& v) const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    vec3 operator-=(const vec3& v);
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    vec3 operator*(const double scalar) const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    vec3 operator*=(const double scalar);
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    vec3 operator/(const double scalar) const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    vec3 operator/=(const double scalar);
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif

    double& operator[](const int i);
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    double operator[](const int i) const;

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
    [[nodiscard]] double dot(const vec3& v) const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    [[nodiscard]] vec3 cross(const vec3& v) const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    double norm() const;
    double normsquared() const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    vec3 normalized() const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif

    vec3 normalized_safe() const;
    void print() const;
    #ifdef GPU_ENABLE
        #pragma acc routine seq
    #endif
    [[nodiscard]] vec3 rot(char axis, double angle) const;
    // [[nodiscard]] vec3 rot(char axis, double angle);
    vec3 arbitrary_orthogonal() const;
};


using mat3 = std::array<vec3, 3>;

inline vec3 operator*(const double s, const vec3& v) { return v * s; }
inline vec3 operator*(const int s,    const vec3& v) { return v * static_cast<double>(s); }

// Output vec3 to console easily.
inline std::ostream&
operator<<(std::ostream& s, const vec3& v)
{
    return s << v.x << ',' << v.y << ',' << v.z;
}

#endif
