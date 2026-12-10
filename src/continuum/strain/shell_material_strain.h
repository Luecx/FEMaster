/**
 * @file shell_material_strain.h
 * @brief Declares the common storage of shell material-point strain measures.
 *
 * Integrated shell sections reconstruct five local material components through
 * the thickness from `ShellGeneralizedStrain`. This file provides their
 * engineering-shear storage, component access and the in-plane basis
 * transformation shared by every shell material strain measure. The concrete
 * measure is carried by derived types such as `ShellMaterialStrainGreenLagrange`,
 * mirroring how `ShellMaterialStressPK2` extends `ShellMaterialStress`.
 *
 * @see shell_material_strain.cpp
 * @see shell_material_strain_green_lagrange.h
 *
 * @author Finn Eggers
 * @date 09.10.2026
 */

#pragma once

#include "../../core/types_eig.h"

namespace fem {

/**
 * @brief Five engineering-shear strain components at a shell material point.
 *
 * Owns [E_xx, E_yy, 2E_xy, 2E_xz, 2E_yz] in the local reference material
 * basis. The missing thickness-normal component is determined by the
 * constitutive plane-stress reduction. Components may also represent increments
 * or variations; callers distinguish their role. Default construction gives zero
 * components, and the type owns no constitutive history.
 */
struct ShellMaterialStrain {
    // Component order, using engineering shear strains
    enum class Component : Index {
        XX      = 0,
        YY      = 1,
        GammaXY = 2,
        GammaXZ = 3,
        GammaYZ = 4
    };

    // Constructs a zero shell material strain
    ShellMaterialStrain() = default;

    // Constructs the state in the order defined by Component
    explicit ShellMaterialStrain(const Vec5& values);

    // Returns a named component by mutable or constant access
    Precision& operator[](Component component);
    Precision  operator[](Component component) const;

    // In-plane basis transformation for the five material-point strain
    // components. The columns of the rotation matrix contain the target
    // in-plane basis vectors expressed in the current basis.
    [[nodiscard]] static Mat5 transformation(const Mat2& rotation);

    // Returns all material-point components by constant or mutable access
    [[nodiscard]] const Vec5& values() const;
    [[nodiscard]] Vec5&       values();

protected:
    // [E_xx, E_yy, 2E_xy, 2E_xz, 2E_yz], or their increments/variations
    Vec5 values_{Vec5::Zero()};
};

} // namespace fem
