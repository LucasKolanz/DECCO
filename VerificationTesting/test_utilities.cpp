// Numerical and file-format baselines for the utilities refactor.
#include "../utilities/Utils.hpp"
#include "../utilities/geometry.hpp"
#include "../utilities/json_io.hpp"
#include "../utilities/MPI_utilities.hpp"
#include "../utilities/matrix3.hpp"
#include "../utilities/rotation.hpp"
#include "../utilities/formatting.hpp"
#include <iostream>
#include "../utilities/connectivity.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <fstream>
#include <sstream>
#ifdef MPI_ENABLE
#include <mpi.h>
#endif

namespace {
void near(double actual, double expected)
{
    assert(std::isfinite(actual));
    assert(std::abs(actual - expected) <= 1e-13 * std::max(1.0, std::abs(expected)));
}

void near(const vec3& actual, const vec3& expected)
{
    for (int i = 0; i < 3; ++i) near(actual[i], expected[i]);
}

void vectors_and_matrices()
{
    const vec3 a{3, 4, 0}, b{1, -2, 3};
    near(a.normsquared(), 25);
    near(a.normalized_safe(), {0.6, 0.8, 0});
    near(a.dot(b), -5);
    near(a.cross(b), {12, -9, -10});
    near(a.rot('z', std::acos(-1.0)/2), {-4, 3, 0});

    // A nonsymmetric matrix makes row/column reversals visible.
    const mat3 matrix{{{1, 2, 3}, {0, 1, 4}, {5, 6, 0}}};
    const mat3 expected{{{-24, 18, 5}, {20, -15, -4}, {-5, 4, 1}}};
    const auto inverse = matrix3::inverse(matrix);
    for (int i = 0; i < 3; ++i) near(inverse[i], expected[i]);
    near(matrix3::multiply(matrix, b), {6, 10, -7});
    near(matrix3::multiply(inverse, matrix3::multiply(matrix, b)), b);
    near(matrix3::determinant(matrix), 1);
    const mat3 swapped{{matrix[1], matrix[0], matrix[2]}};
    near(matrix3::determinant(swapped), -1);
    const mat3 singular{{matrix[0], matrix[0], matrix[2]}};
    near(matrix3::determinant(singular), 0);

    // Off-diagonal inertia terms couple the x and y components.
    const mat3 inertia{{{4, -1, 0}, {-1, 3, 0}, {0, 0, 2}}};
    near(matrix3::determinant(inertia), 22);
    const vec3 momentum{6, -7, 6};
    near(matrix3::multiply(inertia, b), momentum);
    near(matrix3::multiply(matrix3::inverse(inertia), momentum), b);

    // A small positive determinant above the existing cutoff is valid.
    const mat3 tiny{{{1e-30, 0, 0}, {0, 2e-30, 0}, {0, 0, 3e-30}}};
    near(matrix3::determinant(tiny) / 1e-90, 6);
    near(matrix3::multiply(matrix3::inverse(tiny), matrix3::multiply(tiny, b)), b);
}

void rotations()
{
    const double half_pi = std::acos(-1.0)/2;
    const vec3 v{2, -3, 5};
    // 120 degrees about (1,1,1) cycles the coordinate axes.
    const rotation cyclic(0.5, vec3{0.5, 0.5, 0.5});
    const vec3 expected{5, 2, -3};
    near(quatRotate(cyclic, v), expected);
    near(cyclic.rotate_vector(v), expected);
    near(cyclic.localToWorld(v), expected);
    near(cyclic.worldToLocal(expected), v);
    near((cyclic * cyclic.conj()).localToWorld(v), v);

    // The full quaternion product also scales by |q|^2 for non-unit input.
    const rotation scaled(1, vec3{1, 1, 1});
    near(scaled.rotate_vector(v), 4.0 * expected);

    // Quarter turns do not commute. Compound assignment applies the new
    // world-frame rotation on the left, while body-frame integration uses the right.
    const double h = std::sqrt(0.5);
    const rotation x_turn(h, vec3{h, 0, 0});
    const rotation z_turn(h, vec3{0, 0, h});
    auto combined = z_turn;
    combined *= x_turn;
    near(combined.localToWorld(v), {3, -5, 2});
    near((z_turn * x_turn).localToWorld(v), expected);
    near(combined.worldToLocal(combined.localToWorld(v)), v);
    near(combined.conj().localToWorld(v), combined.worldToLocal(v));
    near(quatRotate(combined, v), combined.localToWorld(v));
    near(combined.localToWorld(v).norm(), v.norm());

    rotation orientation;
    orientation.exponential_integrate({0, 0, 1}, half_pi);
    near(orientation.localToWorld(v), {3, 2, 5});
    // A second turn about the body x axis distinguishes multiplication order.
    orientation.exponential_integrate({1, 0, 0}, half_pi);
    near(orientation.localToWorld(v), expected);
    orientation.exponential_integrate({0, 0, 0}, 1.0);
    near(orientation.rotate_vector(v), expected);
    near(orientation.w*orientation.w + orientation.get_vec().normsquared(), 1);
}

void check_geometry()
{
    const vec3 direction{3, 4, 0};
    const auto basis = geometry::local_coordinates(geometry::to_double3(direction));
    near(geometry::to_vec3(basis.x), {0.6, 0.8, 0});
    near(geometry::to_vec3(basis.y), {0.8, -0.6, 0});
    near(geometry::to_vec3(basis.z), {0, 0, 1});
    const auto shift = geometry::perpendicular_shift(basis, 5, -2);
    near(shift, {4, -3, -2});
    near(shift.dot(direction), 0);

    const vec3 origin{0, 0, 0}, velocity{2, 0, 0};
    assert(geometry::line_sphere_intersect(origin, velocity, {4, 0, 0}, 1));
    assert(geometry::line_sphere_intersect(origin, velocity, {4, 1, 0}, 1));
    assert(!geometry::line_sphere_intersect(origin, velocity, {4, 1.1, 0}, 1));
    // Existing predicate tests the infinite line in both directions.
    assert(geometry::line_sphere_intersect(origin, velocity, {-4, 0, 0}, 1));

    // An oblique direction exercises all three components and the sign of each axis.
    const vec3 oblique{3, 4, 12};
    near(geometry::to_vec3(geometry::to_double3(oblique)), oblique);
    const auto frame = geometry::local_coordinates(geometry::to_double3(oblique));
    near(geometry::to_vec3(frame.x), oblique / 13.0);
    near(geometry::to_vec3(frame.y), {0.8, -0.6, 0});
    near(geometry::to_vec3(frame.z), {-36.0/65, -48.0/65, 5.0/13});
    const auto displacement = geometry::perpendicular_shift(frame, -3, 4);
    near(displacement.norm(), 5);
    near(displacement.dot(oblique), 0);
    near(perpendicular_shift(frame, -3, 4), displacement);

    // Translate the line and reverse its direction without changing tangency.
    const vec3 start{1, 2, -3}, center{5, 2, -1};
    assert(geometry::line_sphere_intersect(start, {-7, 0, 0}, center, 2));
    assert(!geometry::line_sphere_intersect(start, {7, 0, 0}, center, 1.99));
    assert(geometry::line_sphere_intersect(center, oblique, center, 2));
}

void check_connectivity()
{
    vec3 pos[] = {{0, 0, 0}, {2.01, 0, 0}, {4.02, 0, 0}};
    double radii[] = {1, 1, 1};
    assert(connectivity::is_connected(pos, radii, 1));
    assert(connectivity::is_connected(pos, radii, 3)); // Chain within the 1% tolerance.
    pos[2].x = 4.04;
    assert(!connectivity::is_connected(pos, radii, 3));
    radii[2] = 1.1;
    assert(connectivity::is_connected(pos, radii, 3));

    const double unit[] = {1, 1, 1, 1};
    vec3 pair[] = {{0, 0, 0}, {2.02, 0, 0}};
    assert(!connectivity::is_connected(pair, unit, 2));
    pair[1].x = std::nextafter(2.02, 0.0);
    assert(connectivity::is_connected(pair, unit, 2));
    const vec3 chain[] = {{0,0,0}, {6,0,0}, {4,0,0}, {2,0,0}};
    assert(connectivity::is_connected(chain, unit, 4));

    // Independently compute transitive closure for every subset of six sites.
    const vec3 sites[] = {{0,0,0}, {4,0,0}, {2,0,0}, {2,2,0}, {4,2,0}, {0,0,0}};
    const double sizes[] = {1, 0.9, 1.1, 1, 1, 0.5};
    for (unsigned mask = 1; mask < 64; ++mask) {
        vec3 points[6];
        double r[6];
        int n = 0;
        for (int i = 0; i < 6; ++i) {
            if (!(mask & (1u << i))) continue;
            points[n] = sites[i];
            r[n++] = sizes[i];
        }
        bool path[6][6] = {};
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                path[i][j] = (points[i] - points[j]).norm() < 1.01 * (r[i] + r[j]);
        for (int k = 0; k < n; ++k)
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    path[i][j] |= path[i][k] && path[k][j];
        assert(connectivity::is_connected(points, r, n) ==
               std::all_of(path[0], path[0] + n, [](bool reachable) { return reachable; }));
    }
}

void formatting_and_input(const std::string& folder)
{
    const vec3 vector{1, 0, -2};
    assert(formatting::scientific(vector, 6) == vToSci(vector));
    assert(formatting::scientific(vector) == scientific(vector));
    assert(formatting::scientific(1.25, 6) == dToSci(1.25));
    assert(formatting::scientific(1.25) == scientific(1.25));
    assert(formatting::scientific(-0.125, 2) == "-1.25e-01");
    assert(formatting::decimal_prefix(-12.987, 5) == "-12.9");
    assert(formatting::decimal_prefix(1.0, 0).empty());

    std::ostringstream output;
    auto* previous = std::cerr.rdbuf(output.rdbuf());
    formatting::title_bar("ABC");
    titleBar(std::string(63, 'x'));
    std::cerr.rdbuf(previous);
    const std::string edge(29, '=');
    assert(output.str() == "\n" + edge + " ABC " + edge + "\n\n" +
                           "\n " + std::string(63, 'x') + " \n\n");

    assert(dToSci(1.25) == "1.250000e+00");
    assert(vToSci({1, 0, -2}) == "1.000000e+00,0.000000e+00,-2.000000e+00");
    assert(scientific(1.25) == "1.250000000000000e+00");
    assert(scientific(vec3{1, 0, -2}) ==
           "1.000000000000000e+00,0.000000000000000e+00,-2.000000000000000e+00");
    assert(rounder(12.345, 4) == "12.3"); // Character truncation.
    if (getRank() == 0) {
        std::ofstream out(folder + "/input.json");
        out << R"({"dataFormat":"csv","N":8})";
        assert(out.good());
    }
    MPIsafe_barrier();
    const auto config = json_io::read_input(folder);
    int count = -1;
    json_io::set_attribute(config, "N", count);
    assert(count == 8);
    json_io::set_attribute(config, "absent", count);
    assert(count == 8);
    assert(json_io::read_input(folder + "/") == config);
}

void communication()
{
    const int rank = getRank();
    assert(rank >= 0 && rank < getSize());
    std::string text = rank == 0 ? "DECCO" : "";
    int count = rank == 0 ? 8 : 0;
    double value = rank == 0 ? 0.125 : 0;
    MPIsafe_bcast_string(text, 0);
    MPIsafe_bcast_int(count, 0);
    MPIsafe_bcast_double(value, 0);
    assert(text == "DECCO" && count == 8 && value == 0.125);
    std::ostringstream stream;
    MPIsafe_print(stream, text);
    assert(stream.str() == (rank == 0 ? text : ""));
    const int root = getSize() - 1;
    const std::string binary("a\0b", 3);
    text = rank == root ? binary : "longer text";
    MPIsafe_bcast_string(text, root);
    assert(text == binary);
    if (rank == root) text.clear();
    MPIsafe_bcast_string(text, root);
    assert(text.empty());
    assert(MPIsafe_all_true(true));
    assert(!MPIsafe_all_true(rank != root));
#ifndef MPI_ENABLE
    assert(rank == 0 && getSize() == 1);
#endif
}
}

int main(int argc, char** argv)
{
#ifdef MPI_ENABLE
    MPI_Init(&argc, &argv);
#endif
    assert(argc == 2);
    vectors_and_matrices();
    rotations();
    check_geometry();
    check_connectivity();
    formatting_and_input(argv[1]);
    communication();
    MPIsafe_print(std::cout, "Utility regression checks passed.\n");
#ifdef MPI_ENABLE
    MPI_Finalize();
#endif
}
