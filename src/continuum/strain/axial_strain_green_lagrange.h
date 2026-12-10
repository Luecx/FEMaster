/**
 * @file axial_strain_green_lagrange.h
 * @brief Declares the scalar axial Green-Lagrange strain measure.
 *
 * The axial Green-Lagrange strain E_xx = 0.5 * (lambda^2 - 1) is defined in the
 * reference member direction and is work-conjugate to axial PK2 stress. Truss
 * elements construct total strains or their linearized increments; constitutive
 * evaluation and ownership of material history remain with the material model
 * and its caller.
 *
 * @see axial_strain_green_lagrange.cpp
 * @see axial_strain.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#pragma once

#include "axial_strain.h"

namespace fem {

/**
 * @brief Scalar axial Green-Lagrange strain in the reference member direction.
 *
 * Stores E_xx, or an increment/variation dE_xx. Nonlinear constitutive
 * evaluation requires a total state; increments enter through dS/dE.
 * Linearization about the undeformed state gives the infinitesimal axial strain.
 * `AxialStressPK2` is its work-conjugate stress representation.
 */
struct AxialStrainGreenLagrange : AxialStrain {
    // Constructs a zero axial Green-Lagrange strain
    AxialStrainGreenLagrange() = default;

    // Constructs directly from the axial Green-Lagrange strain value
    explicit AxialStrainGreenLagrange(Precision value);

    // Computes E_xx = 0.5 * (stretch^2 - 1) from the axial stretch
    static AxialStrainGreenLagrange from_stretch(Precision stretch);
};

} // namespace fem
