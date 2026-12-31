/**
 * @file jkr_initialization.hpp
 * @brief Assign material constants and derive packed Wada pair properties.
 * @ingroup decco_interactions
 * @see @ref decco_contact_reference
 */
#pragma once

// Existing global types/names are retained for source compatibility.
#include "interactions/interaction_parameters.hpp"
/// @brief Single-surface properties used to initialize one material per job.
/// @ingroup decco_interactions
struct material_properties
{
    double surfaceEnergyperUnitArea; ///< Single-surface energy [erg/cm²].
    double youngsModulus; ///< Young's modulus [dyn/cm²].
    double shearModulus; ///< Tabulated shear modulus [dyn/cm²].
    double poissonRatio; ///< Poisson ratio [dimensionless].
    double density; ///< Density used for generated monomer masses [g/cm³].
};

/// Quartz constants attributed to Wada (2007) in the original implementation.
const material_properties quartz_mat = {25.0,54e10,23.0769e10,0.17,2.6};
/// Amorphous carbon preset. The original source cites Silva, Properties of Amorphous
/// Carbon, pp. 141 and 149, for the tetrahedral amorphous carbon values and surface energy.
const material_properties aCarbon_mat = {25.0,250e10,1.04167e12,0.2,2.7};

class Ball_group;
/// @brief Initialize existing Wada arrays without allocating storage.
/// @ingroup decco_interactions
namespace jkr_initialization {
/**
 * @brief Assign the selected material to every particle.
 * @param[in,out] state Group with allocated material arrays. Particle masses remain unchanged.
 * @param[in] material Quartz or amorphous carbon preset.
 * @warning An unsupported enum value terminates the process.
 */
void JKRpropertiesInit(Ball_group& state, materials material);

/**
 * @brief Compute reduced properties and reference contact radii in packed pair order.
 * @param[in,out] state Group with positive radii, initialized materials and allocated pair storage.
 * @details A single particle has no pairs. This operation leaves contact directions unchanged.
 * @see @ref decco_math_jkr
 */
void JKRreducedInit(Ball_group& state);
}
