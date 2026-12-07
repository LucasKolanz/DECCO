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
}
