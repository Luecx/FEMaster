/**
 * @file section_shell_integrated.h
 * @brief Declares a shell section integrated through the physical thickness.
 *
 * Generalized shell strains are reconstructed at five Simpson points through
 * the thickness. The assigned material model is evaluated at every point and
 * the resulting stresses and tangents are integrated into generalized shell
 * resultants and a consistent section tangent.
 *
 * @see IntegratedShellSection
 * @see ShellSection
 *
 * @author Finn Eggers
 * @date 22.07.2026
 */

#pragma once

#include "section_shell.h"

namespace fem {

/**
 * @brief Shell section with explicit through-thickness material integration.
 *
 * Without an orientation, the geometric shell basis is also the material basis.
 * With an orientation, generalized strains are rotated into the projected
 * section basis before material evaluation and the integrated response is
 * rotated back into the geometric shell basis for assembly.
 */
struct IntegratedShellSection : ShellSection {
    using Ptr = std::shared_ptr<IntegratedShellSection>;

    // Construct a section whose material response is sampled at five composite-
    // Simpson points through the physical thickness. orientation and csys_axis
    // define the local material basis used consistently at all five points.
    IntegratedShellSection(
        material::Material::Ptr    material,
        model::ElementRegion::Ptr  region,
        Precision                  thickness,
        cos::CoordinateSystem::Ptr orientation,
        Index                      csys_axis = 0
    );

    // Reconstruct epsilon(z) = epsilon_0 + z kappa at five physical material
    // points and integrate stress into membrane forces, moments and corrected
    // transverse shear forces. The state pointers identify the first old/new MP
    // rows and material_state_stride advances through their four following rows.
    // Each pair is evaluated with the Green-Lagrange/PK2 material response,
    // and the consistent tangent is integrated by the same rule.
    void evaluate(
        const Vec3&                   position_reference,
        const Mat3&                   shell_basis_global,
        const ShellGeneralizedStrain& strain_shell,
        const Precision*              old_material_state,
        Precision*                    new_material_state,
        Index                         material_state_stride,
        ShellStressResultants&        resultants_shell,
        Mat8&                         tangent_shell
    ) const override;

    // Recover physical Cauchy stress from an exact base generalized strain and
    // deformation gradient followed by one affine perturbation.
    [[nodiscard]] CauchyStress       recover_stress(
        const Vec3&                   position_reference,
        const Mat3&                   shell_basis_global,
        const ShellGeneralizedStrain& strain_base,
        const ShellGeneralizedStrain& strain_increment,
        const Precision*              old_material_state,
        Index                         material_state_stride,
        Precision                     z,
        const Mat3&                   deformation_gradient_base,
        const Mat3&                   deformation_gradient_increment
    ) const override;

    // Integrate the current normal stretch through the reference thickness at the
    // same material points used by evaluate(), reading committed history only.
    [[nodiscard]] Precision          current_thickness(
        const Vec3&                   position_reference,
        const Mat3&                   shell_basis_global,
        const ShellGeneralizedStrain& strain_shell,
        Precision                     thermal_strain,
        const Precision*              old_material_state,
        Index                         material_state_stride
    ) const override;

    // Instance copy with remapped region and rigidly placed orientation
    Section::Ptr instantiate(model::ElementRegion::Ptr region,
                             const Mat3&               rotation,
                             const Vec3&               translation) const override;

    // Five composite-Simpson material points are enumerated for every in-plane
    // shell integration point and stored as consecutive state rows.
    [[nodiscard]] Index num_mp_per_ip() const override { return 5; }
};

} // namespace fem
