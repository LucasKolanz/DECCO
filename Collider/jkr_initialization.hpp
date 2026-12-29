#pragma once

// Existing global types/names are retained for source compatibility.
enum materials {amorphousCarbon,quartz};
struct material_properties
{
    double surfaceEnergyperUnitArea; //(ergs/cm^2 and mJ/m^2) gamma
    double youngsModulus; //(Barye = g/(cm*s^2)) E
    double shearModulus; //(Barye) G = E/(2*(1+nu))
    double poissonRatio; //(unitless) nu
    double density; //(g/cm^3)
};

// const material_properties quartz_mat = {25.0,54e1,23.0769e1,0.17,2.6}; //all from Wada 2007
const material_properties quartz_mat = {25.0,54e10,23.0769e10,0.17,2.6}; //all from Wada 2007
const material_properties aCarbon_mat = {25.0,250e10,1.04167e12,0.2,2.7}; //Properties from page 141 in Properties of Amorphous Carbon by Silva. TAC values used (in the middle of the range used) surface energy from page 149

namespace jkr {
/// @brief Critical rolling displacement [cm] shared by initialization and integration.
inline constexpr double critical_rolling_displacement = 2e-8;
}

class Ball_group;
/// Populate existing JKR arrays; allocation and ownership remain with Ball_group.
namespace jkr_initialization {
/// Requires allocated material arrays. Assigns one supported material to all particles.
void JKRpropertiesInit(Ball_group& state, materials material);
/// Requires allocated pair arrays and initialized positive radii/material properties.
/// Pair index is A*(A-1)/2+B for B<A. Does not allocate or alter particle properties.
void JKRreducedInit(Ball_group& state);
}
