#include "math.hpp"
#include "MPI_utilities.hpp"
#include "formatting.hpp"
#include <iostream>

mat3 inverse3x3(const mat3& A)
{
    double A_det = A[0][0]*(A[1][1]*A[2][2] - A[1][2]*A[2][1]) -
                     A[0][1]*(A[1][0]*A[2][2] - A[1][2]*A[2][0]) +
                     A[0][2]*(A[1][0]*A[2][1] - A[1][1]*A[2][0]);

    if (A_det <= 1e-100)
    {
        MPIsafe_print(std::cerr,"ERROR: matrix determinent is "+formatting::scientific(A_det, 6)+". Exiting to avoid divide by zero. Now exiting. . .\n");
        MPIsafe_exit(-1);
    }

    double inv_A_det = 1.0/A_det;
    mat3 A_inverse = {{
        vec3{(A[1][1]*A[2][2] - A[1][2]*A[2][1]) * inv_A_det, (A[0][2]*A[2][1] - A[0][1]*A[2][2]) * inv_A_det, (A[0][1]*A[1][2] - A[0][2]*A[1][1]) * inv_A_det},
        vec3{(A[1][2]*A[2][0] - A[1][0]*A[2][2]) * inv_A_det, (A[0][0]*A[2][2] - A[0][2]*A[2][0]) * inv_A_det, (A[0][2]*A[1][0] - A[0][0]*A[1][2]) * inv_A_det},
        vec3{(A[1][0]*A[2][1] - A[1][1]*A[2][0]) * inv_A_det, (A[0][1]*A[2][0] - A[0][0]*A[2][1]) * inv_A_det, (A[0][0]*A[1][1] - A[0][1]*A[1][0]) * inv_A_det}
    }};

    return A_inverse;
}

vec3 matTimesVec(const mat3& A, const vec3& v)
{
    return 
    {
        A[0][0]*v[0] + A[0][1]*v[1] + A[0][2]*v[2],
        A[1][0]*v[0] + A[1][1]*v[1] + A[1][2]*v[2],
        A[2][0]*v[0] + A[2][1]*v[1] + A[2][2]*v[2],
    };
}