#include "../Collider/ball_group.hpp"
#include "../utilities/random_engine.hpp"
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>

static void initialize(Ball_group& balls, double monomer_mass)
{
    for (int i = 0; i < balls.attrs.num_particles; ++i) {
        balls.pos[i] = {3.0*(i - 0.5*(balls.attrs.num_particles-1)),0,0};
        balls.vel[i] = balls.w[i] = {0,0,0};
        balls.m[i] = monomer_mass;
        balls.moi[i] = balls.calc_moi(balls.R[i], monomer_mass);
        balls.group[i] = 0;
    }
    balls.attrs.interactions.vdw.hamaker_constant = 1;
    balls.getMass();
    balls.attrs.initial_radius = balls.getRadius(balls.getCOM());
}

static double run(simType kind, int policy, double impact, bool single, bool one_argument)
{
    random_engine::seed_generators(1234);
    Ball_group projectile(single ? 1 : 2, interactions::linear_vdw);
    Ball_group target(single ? 1 : 3, interactions::linear_vdw);
    initialize(projectile, 2);
    initialize(target, 5);
    target.attrs.typeSim = kind;
    target.attrs.impactParameter = impact;
    target.attrs.v_custom = 7;
    target.attrs.eta = policy >= 2 ? 2 : -1;
    target.attrs.temp = (policy == 1 || policy == 3) ? 100 : -1;
    if (one_argument) target.overwrite_v_custom(projectile);
    else target.overwrite_v_custom(projectile, target);
    const double speed = target.attrs.v_custom;
    assert(std::isfinite(speed) && speed > 0);
    if (policy == 0) assert(speed == 7);
    if (one_argument) target.pos_and_vel_for_collision(projectile);
    else target.pos_and_vel_for_collision(projectile, target);
    const vec3 momentum = projectile.getVCOM()*projectile.attrs.m_total + target.getVCOM()*target.attrs.m_total;
    assert(momentum.norm() < 1e-11);
    assert(std::abs((projectile.getVCOM() - target.getVCOM()).norm() - speed) < 1e-11);
    if (kind == collider) {
        assert(projectile.getVCOM().x < 0 && target.getVCOM().x > 0);
        assert(projectile.getVCOM().y == 0 && projectile.getVCOM().z == 0);
    }
    // Geometry and RNG outputs provide a stable before/after comparison fixture.
    std::cout << kind << ' ' << policy << ' ' << impact << ' ' << single << ' ' << one_argument << ' ' << speed << '\n';
    for (Ball_group* balls : {&projectile, &target})
        for (int i = 0; i < balls->attrs.num_particles; ++i)
            for (int k = 0; k < 3; ++k)
                std::cout << balls->pos[i][k] << ' ' << balls->vel[i][k] << '\n';
    projectile.freeMemory();
    target.freeMemory();
    return speed;
}

int main()
{
    std::cout << "==============STARTING COLLISION SETUP TESTS=============="<<std::endl;
    std::cout << std::setprecision(17);
    for (simType kind : {collider, BPCA, BCCA, BAPA})
        for (double impact : {0.25, -1.0})
            for (bool single : {false, true})
                for (bool one_argument : {false, true}) {
                    run(kind, 0, impact, single, one_argument);
                    run(kind, 1, impact, single, one_argument);
                    const double eta_speed = run(kind, 2, impact, single, one_argument);
                    const double both_speed = run(kind, 3, impact, single, one_argument);
                    assert(eta_speed == both_speed); // eta retains precedence over temperature.
                }
    std::cout << "==============END COLLISION SETUP TESTS==============\n"<<std::endl;
}
