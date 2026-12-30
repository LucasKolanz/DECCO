// Initial-force fixtures only: no time integration or simulation files.
#include "../Collider/ball_group.hpp"
#include "../Collider/initial_forces.hpp"
#include "../Collider/interactions/wada_contact.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>

namespace {
void near(double actual, double expected, double scale = 1.0)
{
    assert(std::isfinite(actual));
    assert(std::abs(actual - expected) <= 1e-10 * std::max(scale, std::abs(expected)));
}

void near(const vec3& actual, const vec3& expected, double scale = 1.0)
{
    for (int k = 0; k < 3; ++k) near(actual[k], expected[k], scale);
}

void setup(Ball_group& b, bool jkr = false)
{
    b.attrs.interactions.models = jkr ? interactions::wada : interactions::linear_vdw;
    b.attrs.weld = false;
    b.attrs.interactions.linear.loading_stiffness = 8;
    b.attrs.G = 0;
    b.attrs.interactions.vdw.hamaker_constant = 0;
    b.attrs.interactions.linear.sliding_friction = 0;
    b.attrs.interactions.linear.rolling_friction = 0;
    b.attrs.interactions.vdw.min_effective_separation = 1;
    b.KE = b.PE = 0;
    b.mom = b.ang_mom = {0,0,0};
    for (int i = 0; i < b.attrs.num_particles; ++i) {
        b.R[i] = b.m[i] = 1;
        b.moi[i] = 0.4;
        b.pos[i] = {3.0*i,0,0};
        b.vel[i] = b.velh[i] = b.w[i] = b.wh[i] = {0,0,0};
        b.acc[i] = b.aacc[i] = {99,99,99};
        b.group[i] = i;
        if (jkr) b.wada.q[i] = {1,{0,0,0}};
    }
    for (int e = 0; e < b.attrs.num_pairs; ++e) b.distances[e] = -99;
}

void contact_and_friction()
{
    Ball_group b(2, interactions::linear_vdw);
    setup(b);
    b.pos[1] = {1.5,0,0};
    b.m[0] = 2;
    b.m[1] = 3;
    b.moi[0] = 0.8;
    b.moi[1] = 1.2;
    b.attrs.interactions.linear.sliding_friction = 0.3;
    b.vel[0] = {0,2,0};
    b.KE = 10;
    b.PE = 5;
    b.mom = {1,0,0};
    b.ang_mom = {0,1,0};
    b.init_conditions();
    // Overlap=.5, spring force=2, sliding force=.6, lever arm=.75.
    near(b.acc[0], {-1,-0.3,0});
    near(b.acc[1], {2.0/3,0.2,0});
    near(b.aacc[0], {0,0,-0.45/0.8});
    near(b.aacc[1], {0,0,-0.45/1.2});
    near(b.distances[0], 1.5);
    near(b.KE, 14);
    near(b.PE, 6);
    near(b.mom, {1,4,0});
    near(b.ang_mom, {0,1,0});
    near(b.m[0]*b.acc[0] + b.m[1]*b.acc[1], {0,0,0});
    near(b.pos[0].cross(b.m[0]*b.acc[0]) + b.pos[1].cross(b.m[1]*b.acc[1])
         + b.moi[0]*b.aacc[0] + b.moi[1]*b.aacc[1], {0,0,0});

    // Calling the module directly resets accelerations but adds to diagnostics.
    initial_forces::init_conditions(b);
    near(b.acc[0], {-1,-0.3,0});
    near(b.KE, 18);
    near(b.PE, 7);
    near(b.mom, {1,8,0});
    // Isolate rolling: opposite spin torques without a rolling linear force.
    b.attrs.interactions.linear.sliding_friction = 0;
    b.attrs.interactions.linear.rolling_friction = 0.2;
    b.w[1] = {0,0,2};
    b.init_conditions();
    near(b.acc[0], {-1,0,0});
    near(b.acc[1], {2.0/3,0,0});
    near(b.aacc[0], {0,0,0.3/0.8});
    near(b.aacc[1], {0,0,-0.3/1.2});
    b.freeMemory();
}

void noncontact_and_pair_history()
{
    Ball_group b(2, interactions::linear_vdw);
    setup(b);
    b.attrs.interactions.vdw.hamaker_constant = 6;
    // Unit spheres at distance 3: gap 1, VDW force=64/675.
    // A smaller gap is clamped to h_min=1 by the existing initializer.
    const double force = 64.0/675;
    const double potential = -(2.0/5 + 2.0/9 + std::log(5.0/9));
    for (double distance : {3.0, 2.25, 2.0}) {
        b.pos[1] = {distance,0,0};
        b.PE = 0;
        b.init_conditions();
        near(b.acc[0], {force,0,0});
        near(b.acc[1], {-force,0,0});
        near(b.aacc[0], {0,0,0});
        near(b.aacc[1], {0,0,0});
        near(b.PE, potential);
        near(b.distances[0], distance);
    }
    // Match subsequent linear steps even when a legacy input supplies nonzero G.
    b.pos[1] = {1.5,0,0};
    for (double gravity : {0.0, 9.0}) {
        b.attrs.G = gravity;
        b.PE = 0;
        b.init_conditions();
        near(b.acc[0], {force - 2,0,0});
        near(b.acc[1], {2 - force,0,0});
        near(b.PE, potential + 1);
    }
    b.freeMemory();

    Ball_group three(3, interactions::linear_vdw);
    setup(three);
    three.pos[2] = {7,0,0};
    three.init_conditions();
    // Packed slots: (1,0), (2,0), (2,1).
    near(three.distances[0], 3);
    near(three.distances[1], 7);
    near(three.distances[2], 4);
    three.freeMemory();
}

void welded_groups()
{
    for (bool same_group : {true, false}) {
        Ball_group b(2, interactions::linear_vdw);
        setup(b);
        b.pos[1] = {1.5,0,0};
        b.attrs.weld = true;
        b.group[1] = same_group ? 0 : 1;
        b.allocate_weld_group(same_group ? 1 : 2);
        b.init_conditions();
        if (same_group) {
            near(b.acc[0], {0,0,0});
            near(b.acc[1], {0,0,0});
            near(b.rigid.acc[0], {0,0,0});
            near(b.rigid.aacc[0], {0,0,0});
            near(b.rigid.mass[0], 2);
            near(b.PE, 0);
            near(b.distances[0], -99); // Internal pairs are skipped entirely.
        } else {
            near(b.acc[0], {-2,0,0});
            near(b.acc[1], {2,0,0});
            near(b.rigid.acc[0], {-2,0,0});
            near(b.rigid.acc[1], {2,0,0});
            near(b.rigid.aacc[0], {0,0,0});
            near(b.rigid.aacc[1], {0,0,0});
            near(b.PE, 1);
        }
        b.freeMemory();
    }
}

void adhesive_history()
{
    using namespace interactions;
    Ball_group b(2, wada);
    b.R[0] = b.R[1] = 1e-5;
    b.JKRpropertiesInit(quartz);
    b.JKRreducedInit();
    const auto& w = b.wada;
    const jkr::Pair p{w.reducedR[0], w.reducedE[0], w.reducedGamma[0]};
    const double alpha = jkr::coefficient<false>(p);
    const double limit = jkr::break_overlap(alpha, p.radius);
    assert(limit < 0);
    const tangential::Directions pair{b.wada, 1, 0, 0};
    auto active = [&](double overlap) {
        return wada_contact::engaged<false>(pair, overlap, alpha, p.radius);
    };
    pair.clear();
    assert(!active(limit / 2)); // Adhesion alone cannot start a new contact.
    assert(active(1e-9));
    pair.store({-1,0,0}, {1,0,0});
    assert(active(limit / 2));
    assert(!active(0) && pair.active());
    assert(!active(limit) && pair.active());
    assert(!active(2 * limit) && !pair.active());
    for (const auto& direction : w.n_hats)
        for (int i = 0; i < 3; ++i) assert(std::isnan(direction[i]));

    const double a = jkr::contact_radius<false>(p.radius, alpha, limit / 2);
    const double rest = jkr::force<false>(p, a, 1.0, 0.0);
    assert(std::isfinite(rest) && rest < 0);
    assert(jkr::force<false>(p, a, 1.0, 1.0) < rest);
    assert(jkr::force<true>(p, a, 1.0, 1.0) == jkr::force<true>(p, a, 1.0, 0.0));
}

void tangential_modes()
{
    using namespace interactions;
    Ball_group b(2, wada);
    const double r = 1e-5;
    b.R[0] = b.R[1] = r;
    b.JKRpropertiesInit(quartz);
    b.JKRreducedInit();
    const auto& w = b.wada;
    const tangential::Directions pair{b.wada, 1, 0, 0};
    double energy = 0;
    auto evaluate = [&](double twist, bool record) {
        return tangential::evaluate<false>(pair, {1,0,0}, {-2*r,0,0}, 1/(2*r), r, r,
                                           {twist,0,0}, {0,0,0}, 1, 1, record, energy);
    };
    const double y = 1e-5, x = std::sqrt(1 - y*y);
    pair.store({-x,y,0}, {x,-y,0});
    const auto slide = evaluate(0, true);
    const double ks = 8 * w.a0[0] * w.reducedGstar[0];
    const double displacement = 2*r*y;
    near(slide.force_a, {0,-ks*displacement*x,0}, 1e-20);
    near(slide.force_b, -slide.force_a, 1e-20);
    near(energy, 0.5 * ks * displacement * displacement, 1e-30);

    pair.store({-x,y,0}, {x,y,0});
    energy = 0;
    const auto roll = evaluate(0, true);
    const double kr = 12 * pi * w.reducedGamma[0];
    near(roll.torque_a, {0,0,w.reducedR[0]*kr*x*r*y}, 1e-25);
    near(roll.torque_b, -roll.torque_a, 1e-25);
    near(energy, 0.5 * kr * r*y * r*y, 1e-30);

    // Above the rolling threshold, clamp the stored energy and move both
    // contact directions towards their undeformed orientations.
    const double tilt = 0.003, cosine = std::sqrt(1 - tilt*tilt);
    pair.store({-cosine,tilt,0}, {cosine,tilt,0});
    energy = 0;
    evaluate(0, true);
    const double critical = WadaParameters::critical_rolling_displacement;
    near(energy, 0.5 * kr * critical * critical, 1e-30);
    for (const auto& direction : w.n_hats) {
        near(direction.norm(), 1);
        assert(direction.y > 0 && direction.y < tilt);
    }

    pair.store({-1,0,0}, {1,0,0});
    const double previous = energy;
    const double angle = 1.0 / (16*pi);
    const double kt = (16.0/3.0) * w.reducedG[0] * std::pow(w.a0[0], 3);
    const auto twist = evaluate(2 * angle, false);
    near(twist.torque_a, {-kt*angle,0,0}, 1e-25);
    near(twist.torque_b, -twist.torque_a, 1e-25);
    assert(energy == previous);
    energy = 0;
    evaluate(angle / 2, true);
    near(energy, 0.5 * kt * (angle / 2) * (angle / 2), 1e-30);
}

void jkr_contacts(materials material)
{
    Ball_group b(3, interactions::wada);
    setup(b, true);
    for (int i = 0; i < 3; ++i) b.R[i] = 1e-5;
    b.JKRpropertiesInit(material);
    b.setMass();
    for (int i = 0; i < 3; ++i) b.moi[i] = 0.4*b.m[i]*b.R[i]*b.R[i];
    b.JKRreducedInit();
    // Prescribe twice the zero-force contact radius, then derive the overlap
    // independently from the JKR indentation relation (no cubic solver here).
    const double radius = b.wada.reducedR[0];
    const double young = b.wada.reducedE[0];
    const double gamma = b.wada.reducedGamma[0];
    const double equilibrium = std::cbrt(9*pi*gamma*radius*radius/(2*young));
    const double contact = 2*equilibrium;
    const double overlap = contact*contact/radius - std::sqrt(2*pi*gamma*contact/young);
    b.pos[1] = {2e-5 - overlap,0,0};
    b.pos[2] = {1e-3,0,0}; // Other two pairs have no contact.
    const double h = std::sqrt(0.5);
    b.wada.q[0] = {h,{0,0,h}};
    b.wada.q[1] = {h,{0,h,0}};
    for (int e = 0; e < 2*b.attrs.num_pairs; ++e) b.wada.n_hats[e] = {9,9,9};
    b.init_conditions_JKR();
    const double force = 6*pi*gamma*radius*(8 - std::sqrt(8.0));
    near(b.m[0]*b.acc[0], {-force,0,0}, force);
    near(b.m[1]*b.acc[1], {force,0,0}, force);
    near(b.acc[2], {0,0,0});
    near(b.moi[0]*b.aacc[0], {0,0,0}, force*radius);
    near(b.moi[1]*b.aacc[1], {0,0,0}, force*radius);
    near(b.aacc[2], {0,0,0});
    // Slot 0 stores A=1, B=0 directions in each particle's local frame.
    near(b.wada.q[1].localToWorld(b.wada.n_hats[0]), {-1,0,0});
    near(b.wada.q[0].localToWorld(b.wada.n_hats[1]), {1,0,0});
    for (int e = 2; e < 6; ++e)
        for (int k = 0; k < 3; ++k) assert(std::isnan(b.wada.n_hats[e][k]));
    assert(std::isfinite(b.PE));
    const double energy = b.PE;
    initial_forces::init_conditions_JKR(b);
    near(b.PE, 2*energy, std::abs(energy));
    // Removing contact must clear its old directions and accelerations.
    b.pos[1] = {1e-4,0,0};
    b.PE = 0;
    b.init_conditions_JKR();
    near(b.PE, 0);
    for (int i = 0; i < 3; ++i) {
        near(b.acc[i], {0,0,0});
        near(b.aacc[i], {0,0,0});
    }
    for (int e = 0; e < 6; ++e)
        for (int k = 0; k < 3; ++k) assert(std::isnan(b.wada.n_hats[e][k]));
    b.freeMemory();
}

void single_particle(bool jkr)
{
    Ball_group b(1, jkr ? interactions::wada : interactions::linear_vdw);
    setup(b, jkr);
    b.pos[0] = {2,0,0};
    b.vel[0] = {0,3,0};
    b.w[0] = {0,0,2};
    b.KE = 10;
    b.PE = 5;
    b.mom = {1,0,0};
    b.ang_mom = {0,1,0};
    if (jkr) b.init_conditions_JKR();
    else b.init_conditions();
    near(b.KE, 15.3);
    near(b.PE, 5);
    near(b.mom, {1,3,0});
    near(b.ang_mom, {0,1,6.8});
    near(b.acc[0], {0,0,0});
    near(b.aacc[0], {0,0,0});
    b.freeMemory();
}
}

int main()
{
    contact_and_friction();
    noncontact_and_pair_history();
    welded_groups();
    adhesive_history();
    tangential_modes();
    jkr_contacts(quartz);
    jkr_contacts(amorphousCarbon);
    single_particle(false);
    single_particle(true);
    std::cout << "Initial force checks passed.\n";
}
