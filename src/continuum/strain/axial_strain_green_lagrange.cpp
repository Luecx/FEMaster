/**
 * @file axial_strain_green_lagrange.cpp
 * @brief Implements construction of axial Green-Lagrange strain.
 *
 * The implementation reuses the scalar `AxialStrain` storage while preserving
 * the Green-Lagrange type, and builds the total strain from the axial stretch.
 *
 * @see axial_strain_green_lagrange.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#include "axial_strain_green_lagrange.h"

namespace fem {

// Preserve the Green-Lagrange type while using common scalar storage
AxialStrainGreenLagrange::AxialStrainGreenLagrange(Precision value)
    : AxialStrain(value) {}

/**
 * @brief Constructs axial Green-Lagrange strain from the stretch ratio.
 *
 * The stretch lambda is the current length divided by the reference length.
 * This constructs the total strain E_xx = 0.5 * (lambda^2 - 1), rather than
 * a linearized increment about a supplied base state. No material state changes.
 *
 * @param stretch Axial stretch ratio supplied by the element kinematics.
 * @return Total axial Green-Lagrange strain in the reference direction.
 */
AxialStrainGreenLagrange AxialStrainGreenLagrange::from_stretch(Precision stretch) {
    // Construct the axial component of E = 0.5 * (F^T F - I).
    return AxialStrainGreenLagrange(Precision(0.5) * (stretch * stretch - Precision(1)));
}

} // namespace fem
