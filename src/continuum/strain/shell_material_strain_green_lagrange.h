/**
 * @file shell_material_strain_green_lagrange.h
 * @brief Declares Green-Lagrange strain components at a shell material point.
 *
 * The five retained Green-Lagrange components are work-conjugate to
 * `ShellMaterialStressPK2`. Material models supply the PK2 response and determine
 * the missing thickness-normal strain under the plane-stress condition S33 = 0.
 * Generalized shell kinematics and thickness integration remain section and
 * element responsibilities.
 *
 * @see shell_material_strain_green_lagrange.cpp
 * @see shell_material_strain.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#pragma once

#include "shell_material_strain.h"

namespace fem {

/**
 * @brief Five Green-Lagrange strain components at a shell material point.
 *
 * Owns [E_xx, E_yy, 2E_xy, 2E_xz, 2E_yz] in the local reference material basis.
 * Components may also represent increments or variations; callers use the
 * material tangent for increments. `ShellGeneralizedStrain` separately
 * represents membrane, curvature and shear quantities before reconstruction at
 * a thickness point.
 */
struct ShellMaterialStrainGreenLagrange : ShellMaterialStrain {
    // Constructs a zero shell Green-Lagrange strain
    ShellMaterialStrainGreenLagrange() = default;

    // Constructs the state in the order defined by Component
    explicit ShellMaterialStrainGreenLagrange(const Vec5& values);

    // Expresses the Green-Lagrange components in a rotated in-plane basis
    [[nodiscard]] ShellMaterialStrainGreenLagrange transformed(const Mat2& rotation) const;
};

} // namespace fem
