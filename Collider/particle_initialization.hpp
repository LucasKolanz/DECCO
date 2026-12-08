#pragma once
class Ball_group;

/// Particle generation and placement. Uses the existing shared random generator.
/// Owns no storage; allocation remains with Ball_group.
namespace particle_initialization {
void generate_ball_field(Ball_group& state, const int nBalls);
void sphereInit(Ball_group& state);
void setRadii(Ball_group& state);
void setMass(Ball_group& state);
void placeBalls(Ball_group& state, const int nBalls);
/// Legacy geometric overlap removal; moves positions and clears acc (scratch).
/// Like the const Ball_group entry point, mutates pointer-owned arrays. Requires
/// positive cached r_min, distinct centers, and nonzero accumulated displacement
/// for each overlapping particle. Has no iteration limit or convergence guarantee.
/// Does not update velocities, rigid state, or derived aggregate properties.
void pushApart(const Ball_group& state);
}
