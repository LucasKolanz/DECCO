/**
 * @defgroup decco_collision_setup Aggregate generation and collision setup
 * @brief Build the seed population, select projectiles and set collision geometry.
 * @details See @ref decco_collision_guide for input choices and worked examples.
 */

/**
 * @file particle_initialization.hpp
 * @brief Generate monomer properties and place the initial population.
 * @ingroup decco_collision_setup
 */
#pragma once
class Ball_group;

/// @brief Generate monomer properties and place the initial population.
/// @ingroup decco_collision_setup
namespace particle_initialization {

/**
 * @brief Allocate a seed and initialize material, radii, masses, placement and cached properties.
 * @param[in,out] state Fresh group with generation settings and model selection.
 * @param[in] nBalls Positive number of monomers to create.
 * @details The caller assigns group IDs and initializes the stage forces.
 */
void generate_ball_field(Ball_group& state, const int nBalls);

/**
 * @brief Set spherical inertias, clear spins, draw positions and apply placement rules.
 * @param[in,out] state Allocated particles with valid radii and masses.
 * @details Samples every position before applying the one- and two-body overrides.
 */
void sphereInit(Ball_group& state);

/**
 * @brief Assign constant or sampled monomer radii in cm.
 * @param[in,out] state Allocated group with scaleBalls and a configured distribution.
 * @pre Lognormal sampling requires positive scaleBalls and lnSigma.
 * @see random_sampling::lognorm_dist
 */
void setRadii(Ball_group& state);

/**
 * @brief Compute spherical monomer masses in g from radii in cm.
 * @param[in,out] state Group with radii and density in g/cm³.
 * @details Wada uses initialized particle densities. Linear contact uses the job density.
 */
void setMass(Ball_group& state);

/**
 * @brief Place one or two particles explicitly or resample overlaps in a larger field.
 * @param[in,out] state Group with radii and initial positions. The search can enlarge spaceRange.
 * @param[in] nBalls Particle count matching the allocated seed.
 * @warning The second particle is reset only when genBalls exceeds one.
 * @details The two-particle Wada seed deliberately starts in contact.
 */
void placeBalls(Ball_group& state, const int nBalls);
}
