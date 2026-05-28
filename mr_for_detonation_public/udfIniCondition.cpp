//------------------------------------------------------------------------------------------
//  1D Slab CJ Detonation Initial Condition (public subset)
//
//  Original project: MRSIM-ALIYAH
//  This file contains only the 1D slab CJ detonation initial condition function.
//  Explosive parameter values have been replaced with generic placeholders.
//------------------------------------------------------------------------------------------
#include <cmath>
#include "globaldata.h"

namespace {

// Example CJ parameters (original values replaced for public release)
constexpr double kExamplePcj = 37.0;     // CJ pressure (normalized)
constexpr double kExampleDcj = 8.8;      // CJ detonation velocity (normalized)
constexpr double kExampleP0  = 1.0e-4;   // Ambient pressure (normalized)

// 1D slab CJ initial condition
// Sets CJ (Chapman-Jouguet) state for x <= 1.0, ambient unreacted state for x > 1.0
// U[Emax]: conserved variable array (density, velocity_x, velocity_y, velocity_z, pressure, lambda)
inline void ApplySlabCJCase(Real U[Emax], Real x)
{
    const Real Pcj  = static_cast<Real>(kExamplePcj);
    const Real Dcj  = static_cast<Real>(kExampleDcj);
    const Real Dcj2 = Dcj * Dcj;
    const Real dencj = Dcj2 / (Dcj2 + static_cast<Real>(kExampleP0) - Pcj);
    const Real Uxcj = Dcj * (static_cast<Real>(1.0) - static_cast<Real>(1.0) / dencj);

    if (x <= 1.0) {
        U[DEN]      = dencj;
        U[VX]       = Uxcj;
        U[VY]       = static_cast<Real>(0.0);
        U[VZ]       = static_cast<Real>(0.0);
        U[PRESSURE] = Pcj;
        U[5]        = static_cast<Real>(1.0);  // lambda = 1 (fully reacted)
        return;
    }

    U[DEN]      = static_cast<Real>(1.0);
    U[VX]       = static_cast<Real>(0.0);
    U[VY]       = static_cast<Real>(0.0);
    U[VZ]       = static_cast<Real>(0.0);
    U[PRESSURE] = static_cast<Real>(kExampleP0);
    U[5]        = static_cast<Real>(0.0);      // lambda = 0 (unreacted)
}

} // namespace
