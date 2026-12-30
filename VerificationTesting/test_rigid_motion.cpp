// Public-interface regression: two freely translating and rotating rigid groups.
#include "../Collider/ball_group.hpp"
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>

static void near(const vec3& actual, const vec3& expected, double tol = 1e-10)
{
    assert((actual - expected).norm() < tol);
}

int main()
{
    std::cout << "==============STARTING RIGID MOPTION TESTS=============="<<std::endl;

    Ball_group balls(6, interactions::linear_vdw);
    balls.attrs.weld = true;
    balls.attrs.dt = 0.001;
    balls.allocate_weld_group(2);
    const vec3 centers[] = {{-10,0,0}, {10,0,0}};
    const vec3 velocities[] = {{0.3,-0.1,0.2}, {-0.2,0.1,-0.3}};
    const vec3 omega[] = {{0,0,0.7}, {0,0,-0.4}};
    for (int i = 0; i < 6; ++i) {
        const int g = i / 3;
        const double angle = 2.0 * pi * (i % 3) / 3.0;
        const vec3 offset = {std::cos(angle), std::sin(angle), 0};
        balls.group[i] = g;
        balls.pos[i] = centers[g] + offset;
        balls.vel[i] = velocities[g] + omega[g].cross(offset);
        balls.w[i] = omega[g];
        balls.acc[i] = {0,0,0};
        balls.aacc[i] = {0,0,0};
    }
    balls.init_weld_vectors();
    balls.group_accs_from_monomer(-1, false);
    const vec3 initial_L[] = {balls.get_group_L_world(0), balls.get_group_L_world(1)};
    std::cout << std::setprecision(17);
    for (int step = 1; step <= 100; ++step) {
        balls.half_step_updates();
        balls.group_accs_from_monomer(step, true);
        balls.full_step_updates(false, 0);
        for (int g = 0; g < 2; ++g) {
            near(balls.calc_group_com(g), centers[g] + velocities[g] * (step * balls.attrs.dt));
            near(balls.get_group_L_world(g), initial_L[g]);
            const int first = 3*g;
            for (int j = 1; j < 3; ++j)
                assert(std::abs((balls.pos[first+j] - balls.pos[first]).norm() - std::sqrt(3.0)) < 1e-10);
        }
        for (int i = 0; i < 6; ++i)
            for (int k = 0; k < 3; ++k)
                std::cout << balls.pos[i][k] << ' ' << balls.vel[i][k] << ' ' << balls.w[i][k] << '\n';
    }
    // An asymmetric force and monomer torque exercise the gyroscopic update too.
    for (int step = 101; step <= 200; ++step) {
        balls.half_step_updates();
        for (int i = 0; i < 6; ++i) {
            balls.acc[i] = {0.02 * i, -0.01 * i, 0.015};
            balls.aacc[i] = {0.01, 0.02 * i, -0.03};
        }
        balls.group_accs_from_monomer(step, true);
        balls.full_step_updates(false, 0);
        for (int i = 0; i < 6; ++i)
            for (int k = 0; k < 3; ++k) {
                assert(std::isfinite(balls.pos[i][k]));
                std::cout << balls.pos[i][k] << ' ' << balls.vel[i][k] << ' ' << balls.w[i][k] << '\n';
            }
    }
    balls.freeMemory();
    std::cout << "==============END RIGID MOPTION TESTS==============\n"<<std::endl;
}
