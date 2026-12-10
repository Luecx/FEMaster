/**
 * @file shell_material_strain_green_lagrange.cpp
 * @brief Implements construction and rotation of shell Green-Lagrange strain.
 *
 * The implementation reuses the five-component storage of `ShellMaterialStrain`
 * while preserving the Green-Lagrange type across in-plane basis rotations.
 *
 * @see shell_material_strain_green_lagrange.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#include "shell_material_strain_green_lagrange.h"

namespace fem {

// Preserve the Green-Lagrange type while using common shell material storage
ShellMaterialStrainGreenLagrange::ShellMaterialStrainGreenLagrange(const Vec5& values)
    : ShellMaterialStrain(values) {}

/**
 * @brief Expresses shell Green-Lagrange components in a rotated in-plane basis.
 *
 * The in-plane symmetric tensor and transverse shear vector are rotated using
 * the same engineering-shear convention as the stored components. The operation
 * applies equally to total strains and their increments or variations and
 * leaves the source strain and material history unchanged.
 *
 * @param rotation Target in-plane basis vectors expressed in the current basis.
 * @return Shell material strain components expressed in the target basis.
 */
ShellMaterialStrainGreenLagrange ShellMaterialStrainGreenLagrange::transformed(const Mat2& rotation) const {
    // Rotate the in-plane tensor components and transverse shear components.
    return ShellMaterialStrainGreenLagrange(transformation(rotation) * values_);
}

} // namespace fem
