#pragma once

#ifndef MATH_HPP
#define MATH_HPP

#include "vec3.hpp"
#include "rotation.hpp"  // Keep quatRotate available to existing callers.

mat3 inverse3x3(const mat3& A);
vec3 matTimesVec(const mat3& A, const vec3& v);

#endif
