#include "../Collider/rigid_body_state.hpp"
#include <cassert>
#include <cmath>
#include <iostream>

int main()
{
    std::cout << "==============STARTING RIGID MOTION TESTS=============="<<std::endl;

    RigidBodyState original;
    original.resize(2, 6);
    assert(original.pos.size() == 2 && original.offset_body.size() == 6);
    original.pos[0] = {1,2,3};
    original.vel[0] = {2,0,0};
    original.acc[0] = {4,0,0};
    original.w[0] = {0,0,0};
    original.aacc[0] = {0,0,0};
    original.q[0] = {1, {0,0,0}};
    original.offset_body[5] = {3,4,5};
    original.mass[0] = 3;
    original.moi_body[0] = {{{1,0,0}, {0,2,0}, {0,0,3}}};
    original.moi_inv_body[0] = {{{1,0,0}, {0,0.5,0}, {0,0,1.0/3}}};
    original.q[1] = {1, {0,0,0}};

    RigidBodyState copy = original;
    RigidBodyState assigned;
    assigned = original;
    copy.pos[0].x = 99;
    copy.offset_body[5].x = 99;
    assigned.mass[0] = 99;
    assigned.moi_body[0][0].x = 99;
    assert(original.pos[0].x == 1 && original.offset_body[5].x == 3);
    assert(original.mass[0] == 3 && original.moi_body[0][0].x == 1);
    copy.release();
    assert(copy.pos.empty() && copy.mass.empty() && copy.offset_body.empty());
    assert(original.pos.size() == 2 && original.offset_body.size() == 6);

    // Constant translational acceleration: x(t)=x0+v0*t+0.5*a*t^2.
    original.half_step(0.5);
    assert(std::abs(original.pos[0].x - 2.5) < 1e-14);
    assert(original.acc[0].norm() == 0 && original.aacc[0].norm() == 0);
    original.acc[0] = {4,0,0};
    original.full_step(0.5);
    assert(std::abs(original.vel[0].x - 4) < 1e-14);

    // Rotate the body's x-axis onto world y; L must be transformed too.
    const double h = std::sqrt(0.5);
    original.q[0] = {h, {0,0,h}};
    original.w[0] = {0,2,0};
    assert((original.angular_momentum(0) - vec3{0,2,0}).norm() < 1e-12);
    original.resize(3, 9);
    assert(original.pos[0].x == 2.5 && original.offset_body[5].x == 3);
    original.release();
    original.release();
    original.resize(1, 2);
    assert(original.pos.size() == 1 && original.offset_body.size() == 2);
    std::cout << "Rigid-body ownership, resizing, integration, and frame checks passed.\n";
    std::cout << "==============END RIGID MOTION TESTS==============\n"<<std::endl;

}
