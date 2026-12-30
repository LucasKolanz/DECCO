// Analytic tests of the monomer-to-rigid-body conversion, without a simulation.
#include "../Collider/ball_group.hpp"
#include "../Collider/rigid_body_dynamics.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>

namespace {
void near(double actual, double expected)
{
    assert(std::isfinite(actual));
    assert(std::abs(actual - expected) <= 1e-12 * std::max(1.0, std::abs(expected)));
}
void near(const vec3& actual, const vec3& expected)
{
    for (int k = 0; k < 3; ++k) near(actual[k], expected[k]);
}
void clear_forces(Ball_group& state)
{
    for (int i = 0; i < state.attrs.num_particles; ++i) {
        state.acc[i] = {0,0,0};
        state.aacc[i] = {0,0,0};
    }
}
}

int main()
{
    std::cout << "==============STARTING RIGID BODY INIT TESTS=============="<<std::endl;

    Ball_group state(3, interactions::linear_vdw);
    state.attrs.weld = true;
    state.attrs.num_groups = 2;
    state.allocate_weld_group(2);
    state.attrs.dt = 0.2;
    state.group[0] = 0;
    state.group[1] = 0;
    state.group[2] = 1;
    state.m[0] = 1;
    state.m[1] = 3;
    state.m[2] = 2;
    for (int i = 0; i < 3; ++i) {
        state.R[i] = 1;
        state.moi[i] = 0.4 * state.m[i];
    }
    state.pos[0] = {-3,0,0};
    state.pos[1] = {1,0,0};
    state.pos[2] = {5,2,0};
    // Body 0 translates at (1,2,3) and rotates at (0,0,2).
    state.vel[0] = {1,-4,3};
    state.vel[1] = {1,4,3};
    state.vel[2] = {-1,0,0};
    state.w[0] = state.w[1] = {0,0,2};
    state.w[2] = {1,0,0};
    clear_forces(state);

    // Public wrappers must preserve the initialization ordering and reset stale state.
    state.rigid.mass[0] = 999;
    state.rigid.acc[0] = {1,2,3};
    state.rigid.aacc[0] = {4,5,6};
    state.init_weld_vectors();
    near(state.rigid.mass[0], 4);
    near(state.rigid.mass[1], 2);
    near(state.rigid.pos[0], {0,0,0});
    near(state.rigid.pos[1], {5,2,0});
    near(state.rigid.offset_body[0], {-3,0,0});
    near(state.rigid.offset_body[1], {1,0,0});
    near(state.rigid.offset_body[2], {0,0,0});
    near(state.rigid.vel[0], {1,2,3});
    near(state.rigid.vel[1], {-1,0,0});
    near(state.rigid.w[0], {0,0,2});
    near(state.rigid.w[1], {1,0,0});
    near(state.rigid.acc[0], {0,0,0});
    near(state.rigid.aacc[0], {0,0,0});
    for (int row = 0; row < 3; ++row) {
        for (int col = 0; col < 3; ++col) {
            const double diagonal = row == 0 ? 1.6 : 13.6;
            near(state.rigid.moi_body[0][row][col], row == col ? diagonal : 0);
            near(state.rigid.moi_inv_body[0][row][col], row == col ? 1.0/diagonal : 0);
        }
    }
    // Reinitialization must not accumulate group mass or alter monomer kinematics.
    state.init_weld_vectors();
    near(state.rigid.mass[0], 4);
    near(state.pos[0], {-3,0,0});
    near(state.vel[0], {1,-4,3});
    near(state.w[0], {0,0,2});

    const double c = std::sqrt(0.5);
    state.rigid.q[0] = {c, {0,0,c}}; // body -> world: 90 degrees about z
    state.calc_offsets_coms();
    near(state.rigid.offset_body[0], {0,3,0});
    near(state.rigid.offset_body[1], {0,-1,0});
    state.group_w_from_monomer();
    near(state.rigid.w[0], {0,0,2});
    state.init_weld_vectors();

    // Force sum = (0,4,0); orbital torque z = 12; intrinsic torque z = 8.
    state.rigid.w[0] = state.rigid.w[1] = {0,0,0};
    state.acc[0] = {0,-2,0};
    state.acc[1] = {0,2,0};
    state.aacc[0] = state.aacc[1] = {0,0,5};
    state.acc[2] = {3,0,0};
    state.aacc[2] = {0,4,0};
    state.group_accs_from_monomer(0, false);
    near(state.rigid.acc[0], {0,1,0});
    near(state.rigid.aacc[0], {0,0,25.0/17.0});
    near(state.rigid.acc[1], {3,0,0});
    near(state.rigid.aacc[1], {0,4,0});

    // Independent Euler-equation fixture: I=(2,3,4), omega=(1,2,3), torque=0.
    clear_forces(state);
    state.rigid.moi_body[0] = {{vec3{2,0,0}, vec3{0,3,0}, vec3{0,0,4}}};
    state.rigid.moi_inv_body[0] = {{vec3{0.5,0,0}, vec3{0,1.0/3.0,0}, vec3{0,0,0.25}}};
    state.rigid.w[0] = {1,2,3};
    state.rigid.wh[0] = {99,99,99}; // initialization must use w, not wh
    state.group_accs_from_monomer(0, false);
    near(state.rigid.aacc[0], {-3,2,-0.5});

    state.rigid.w[0] = {99,99,99};
    state.rigid.wh[0] = {1,2,3};
    state.rigid.wh[1] = {0,0,0};
    rigid_body_dynamics::group_accs_from_monomer(state, 1, true);
    // Predictor omega=(0.7,2.2,2.95); analytic Euler acceleration at that value.
    near(state.rigid.aacc[0], {-3.245,1.3766666666666667,-0.385});
    near(state.rigid.acc[0], {0,0,0});

    // Same body-frame fixture in a rotated world frame.
    state.rigid.q[0] = {c, {0,0,c}};
    state.rigid.w[0] = {-2,1,3};
    state.group_accs_from_monomer(0, false);
    near(state.rigid.aacc[0], {-2,-3,-0.5});
    state.rigid.wh[0] = {-2,1,3};
    state.group_accs_from_monomer(1, true);
    near(state.rigid.aacc[0], {-1.3766666666666667,-3.245,-0.385});

    state.freeMemory();
    std::cout << "Rigid-body conversion, force/torque and gyroscopic checks passed.\n";
    std::cout << "==============END RIGID BODY INIT TESTS==============\n"<<std::endl;

}
