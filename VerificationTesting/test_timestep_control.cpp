#include "../Collider/ball_group.hpp"
#include "../Collider/simulation_runner.hpp"
#include <cassert>
#include <cmath>
#include <iostream>

static void relative_near(double actual, double expected)
{
    assert(std::isfinite(actual) && std::isfinite(expected));
    assert(std::abs(actual - expected) <= 1e-12 * std::abs(expected));
}

static void run(bool jkr, bool dynamic)
{
    Ball_group b(2, jkr ? interactions::wada : interactions::linear_vdw);
    b.attrs.dynamicTime = dynamic;
    b.attrs.density = 2.25;
    b.attrs.fourThirdsPiRho = 4.0/3.0*pi*b.attrs.density;
    b.attrs.interactions.linear.stiffness_prefactor = 1e8;
    b.attrs.interactions.linear.max_overlap_fraction = 0.1;
    b.attrs.interactions.vdw.min_effective_separation = 1e-6;
    b.attrs.interactions.vdw.hamaker_constant = 0; // Isolate the elastic timestep criterion in the first checks.
    b.attrs.interactions.linear.coefficient_of_restitution = 0.4;
    b.attrs.simTimeSeconds = 1e-7;
    b.attrs.timeResolution = 1e-8;
    for (int i = 0; i < 2; ++i) {
        b.R[i] = (i+1)*1e-5;
        b.m[i] = b.attrs.fourThirdsPiRho * std::pow(b.R[i], 3);
        b.moi[i] = b.calc_moi(b.R[i], b.m[i]);
        b.pos[i] = {i*4e-5,0,0};
        b.vel[i] = {double(i+1),0,0};
        b.w[i] = {0,0,0};
    }
    b.calc_helpfuls();
    if (jkr) {
        b.JKRpropertiesInit(quartz);
        b.JKRreducedInit();
    }
    b.calibrate_dt(0, 2.0);
    assert(std::isfinite(b.attrs.dt) && b.attrs.dt > 0);
    assert(b.attrs.steps > 0 && b.attrs.skip > 0);
    if (!jkr) {
        relative_near(b.attrs.interactions.linear.loading_stiffness, 1e8*2e-5*4);
        relative_near(b.attrs.interactions.linear.unloading_stiffness, 0.16*b.attrs.interactions.linear.loading_stiffness);
        // Elastic criterion reduces to dt=0.01*sqrt(m_min/kin).
        relative_near(b.attrs.dt, 0.01*std::sqrt(b.m[0]/b.attrs.interactions.linear.loading_stiffness));
    }
    if (jkr) {
        // Critical contact timescale: t_c^2 = m * delta_c / F_c.
        const double delta_c = std::cbrt(9.0/16.0) * b.wada.a0[0]*b.wada.a0[0]/(3*b.wada.reducedR[0]);
        const double force_c = 3*pi*b.wada.reducedGamma[0]*b.wada.reducedR[0];
        relative_near(b.attrs.dt, 0.014*std::sqrt(b.m[0]*delta_c/force_c));
    }
    assert(b.attrs.steps == static_cast<unsigned long long>(b.attrs.simTimeSeconds / b.attrs.dt) + 1);
    assert(b.attrs.skip == static_cast<unsigned long long>(std::floor(b.attrs.timeResolution / b.attrs.dt)));
    const double first_dt = b.attrs.dt;
    b.updateDTK(4.0);
    if (jkr) relative_near(b.attrs.dt, first_dt); // JKR ignores speed.
    else relative_near(b.attrs.dt, first_dt/2);
    // Rescheduling rounds the full remaining count upward.
    const double before_dt = b.attrs.dt;
    const auto before_steps = b.attrs.steps;
    b.calibrate_dt(1, 1.0);
    // Preserve the fractional ratio until after multiplying by remaining steps.
    assert(b.attrs.steps == static_cast<unsigned long long>(std::ceil((before_dt / b.attrs.dt) * (before_steps - 1))) + 1);
    // Known results for five remaining steps at Step=4. Explicit requested speed
    // reproduces a fixed new dt; set old dt to exercise each scheduling ratio.
    b.calibrate_dt(0, 2.0);
    const double schedule_dt = b.attrs.dt;
    const double ratios[] = {0.5, 0.25, 1.5, 1.0, 2.0};
    const unsigned long long expected[] = {7, 6, 12, 9, 14};
    for (int i = 0; i < 5; ++i) {
        b.attrs.dt = ratios[i] * schedule_dt;
        b.attrs.steps = 9;
        b.calibrate_dt(4, 2.0);
        assert(b.attrs.steps == expected[i]);
        const double remaining_time = 5 * ratios[i] * schedule_dt;
        const double scheduled_time = (b.attrs.steps - 4) * b.attrs.dt;
        assert(scheduled_time >= remaining_time - 1e-12 * remaining_time);
        assert(scheduled_time - remaining_time < b.attrs.dt);
    }
    b.attrs.dt = 0.5 * schedule_dt;
    b.attrs.steps = 4;
    b.calibrate_dt(4, 2.0);
    assert(b.attrs.steps == 4); // No remaining steps must stay zero.
    b.attrs.v_collapse = 3;
    b.attrs.v_max_prev = HUGE_VAL;
    b.calibrate_dt(0, -1.0);
    if (!jkr) relative_near(b.attrs.interactions.linear.loading_stiffness, 1e8*2e-5*9);
    if (!jkr) {
        b.attrs.v_max_prev = 0; // No speed-driven recalibration on this path.
        const double saved_dt = b.attrs.dt;
        b.calibrate_dt(0, -1.0);
        assert(b.attrs.dt == saved_dt);
        b.attrs.interactions.vdw.hamaker_constant = 4.7e-12; // Exercise adhesion contribution as well.
        b.updateDTK(0.01);
        const double adhesion_dt = b.attrs.dt;
        assert(adhesion_dt < 0.01*std::sqrt(b.m[0]/b.attrs.interactions.linear.loading_stiffness));
        b.updateDTK(0.005); // Adhesion dominates at both speeds: dt should not change.
        relative_near(b.attrs.dt, adhesion_dt);
        assert(std::isfinite(b.attrs.dt) && b.attrs.dt > 0);
    }
    if (!jkr) {
        b.attrs.interactions.models = interactions::linear_none;
        b.attrs.v_max_prev = HUGE_VAL;
        b.attrs.v_collapse = 99;
        b.calibrate_dt(0, -1.0);
        relative_near(b.attrs.interactions.linear.loading_stiffness, 1e8*2e-5*4);
        b.vel[0] = b.vel[1] = {0,0,0};
        b.calibrate_dt(0, -1.0);
        relative_near(b.attrs.interactions.linear.loading_stiffness, 1e8*2e-5);
        assert(b.attrs.v_collapse == 0 && std::isfinite(b.attrs.dt) && b.attrs.dt > 0);
    }
    b.attrs.timeResolution = 1e-30;
    b.calibrate_dt(0, 2.0); // Existing output-interval fallback.
    assert(b.attrs.skip == static_cast<unsigned long long>(std::floor(1.0/b.attrs.dt)));
    b.freeMemory();
}

// Measure the normal speed ratio through the CPU integrator, independently
// of how the two stiffnesses are calculated. Start at first contact.
#ifndef GPU_ENABLE
static void dry_rebound(double cor, InteractionModels models = interactions::linear_vdw)
{
    Ball_group b(2, models);
    auto& a = b.attrs;
    a.weld = false;
    a.OMPthreads = 1;
    a.G = 0;
    a.interactions.vdw.hamaker_constant = 0;
    a.interactions.linear.sliding_friction = 0;
    a.interactions.linear.rolling_friction = 0;
    a.interactions.vdw.min_effective_separation = 0.01;
    a.interactions.linear.max_overlap_fraction = 0.1;
    a.interactions.linear.coefficient_of_restitution = cor;
    a.interactions.linear.stiffness_prefactor = 100;
    a.fourThirdsPiRho = 1;
    b.PE = 0;
    for (int i = 0; i < 2; ++i) {
        b.R[i] = b.m[i] = 1;
        b.moi[i] = 0.4;
        b.group[i] = i;
        b.pos[i] = {2.0*i, 0, 0};
        b.vel[i] = {0.5-i, 0, 0};
        b.w[i] = b.acc[i] = b.aacc[i] = {0, 0, 0};
    }
    b.distances[0] = 2;
    b.calc_helpfuls();
    if (models.dry_linear()) {
        a.interactions.vdw = {10, 0};
        a.v_collapse = 99;
        b.calc_v_collapse();
        assert(a.v_collapse == 0);
    }
    b.updateDTK(1.0);
    assert(std::abs(a.dt - 0.001) < 1e-14);
    const double approach = b.vel[0].x - b.vel[1].x;
    for (int step = 1; step <= 2000; ++step) {
        simulation_runner::step(b, step, false);
        if (b.pos[1].x - b.pos[0].x >= 2) {
            const double rebound = b.vel[1].x - b.vel[0].x;
            // Allow finite-step error in the detected turning point.
            assert(std::abs(rebound / approach - cor) < 1e-3);
            b.freeMemory();
            return;
        }
    }
    assert(false && "Dry particles failed to separate");
}
#endif

int main()
{
    std::cout << "==============STARTING TIMESTEP SELECTION AND SCHEDULING TESTS=============="<<std::endl;
#ifndef GPU_ENABLE
    dry_rebound(0.4);
    dry_rebound(1.0);
    dry_rebound(0.4, interactions::linear_none);
    dry_rebound(1.0, interactions::linear_none);
#endif
    for (bool jkr : {false, true})
        for (bool dynamic : {false, true}) run(jkr, dynamic);
    std::cout << "Timestep selection and scheduling checks passed.\n";
    std::cout << "==============END TIMESTEP SELECTION AND SCHEDULING TESTS==============\n"<<std::endl;
}
