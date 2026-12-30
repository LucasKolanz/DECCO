// Extracted from ball_group.cpp/collision_setup.cpp; original authors: Job Guidos and Lucas Kolanz.
#include "potential_energy.hpp"
#include "ball_group.hpp"
#include <cmath>


double potential_energy::calc_noncontact_PE(Ball_group& state)
{
    double PotE = 0;

    if (state.attrs.num_particles > 1)  // Code below only necessary for effects between balls.
    {
        for (int A = 1; A < state.attrs.num_particles; A++) {
            for (int B = 0; B < A; B++) {
                const double sumRaRb = state.R[A] + state.R[B];
                const double dist = (state.pos[A] - state.pos[B]).norm();
                const double overlap = sumRaRb - dist;
                double h = std::fabs(overlap);

                // Check for collision between Ball and otherBall.
                if (overlap > 0) {
                    h = state.attrs.interactions.vdw.min_effective_separation;
                }
                // Van Der Waals PE:
                const double diffRaRb = state.R[A] - state.R[B];
                const double z = sumRaRb + h;
                const double two_RaRb = 2 * state.R[A] * state.R[B];
                const double denom_sum = z * z - (sumRaRb * sumRaRb);
                const double denom_diff = z * z - (diffRaRb * diffRaRb);
                const double U_vdw =
                    -state.attrs.interactions.vdw.hamaker_constant / 6 *
                    (two_RaRb / denom_sum + two_RaRb / denom_diff +
                    log(denom_sum / denom_diff));
                PotE += U_vdw;

                //Gravity PE:
                // PotE += -attrs.G * m[A] * m[B] / dist;
            }
        }
    }
    return PotE;
}

double potential_energy::calc_group_noncontact_PE(const Ball_group_attributes& attrs, Ball_group& projectile, Ball_group& target)
{
    double PotE = 0;
    const double Ra = projectile.getRadius(projectile.getCOM()) + projectile.getRmax()*2;
    const double Rb = target.getRadius(target.getCOM()) + target.getRmax()*2;
    const double sumRaRb = Ra + Rb;
    const double dist = (projectile.getCOM() - target.getCOM()).norm();
    const double overlap = sumRaRb - dist;
    const double h = projectile.getRadius(projectile.getCOM()) + projectile.getRmax()*2 + target.getRadius(target.getCOM()) + target.getRmax() * 2;

    const double diffRaRb = Ra - Rb;
    const double z = sumRaRb + h;
    const double two_RaRb = 2 * Ra * Rb;
    const double denom_sum = z * z - (sumRaRb * sumRaRb);
    const double denom_diff = z * z - (diffRaRb * diffRaRb);
    const double U_vdw =
        -attrs.interactions.vdw.hamaker_constant / 6 *
        (two_RaRb / denom_sum + two_RaRb / denom_diff +
        log(denom_sum / denom_diff));
    PotE += U_vdw;
    // PotE += (-G * projectile.mTotal * target.mTotal / (projectile.getCOM() - target.getCOM()).norm());
    return PotE;
}
