/**
 * @file volume_strain_green_lagrange.h
 * @brief Declares the three-dimensional Green-Lagrange strain measure.
 *
 * Green-Lagrange strain E = 0.5 * (F^T F - I) is defined in the reference
 * configuration and is work-conjugate to second Piola-Kirchhoff stress. It is
 * the strain measure of every Total-Lagrangian element and material path in
 * FEMaster. Linear analyses use the same measure; linearizing E about F = I
 * recovers the infinitesimal strain, so no separate small-strain type exists.
 *
 * @see volume_strain_green_lagrange.cpp
 * @see volume_strain.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#pragma once

#include "volume_strain.h"

namespace fem {

struct RightCauchyGreen;

/**
 * @brief Symmetric Green-Lagrange strain expressed in a reference basis.
 *
 * Stores total strains as well as their increments or variations in the common
 * engineering-shear Voigt representation of `VolumeStrain`. Nonlinear material
 * evaluation requires a total state, while its tangent maps dE to dS.
 * `VolumeStressPK2` supplies the work-conjugate stress representation.
 */
struct VolumeStrainGreenLagrange : VolumeStrain {
    // Constructs a zero Green-Lagrange strain
    VolumeStrainGreenLagrange() = default;

    // Constructs from [xx, yy, zz, gamma_yz, gamma_xz, gamma_xy]
    explicit VolumeStrainGreenLagrange(const Vec6& voigt);

    // Constructs from the symmetric Green-Lagrange tensor
    explicit VolumeStrainGreenLagrange(const Mat3& tensor);

    // Expresses the Green-Lagrange strain in another reference basis
    [[nodiscard]] VolumeStrainGreenLagrange transformed(const cos::Basis& from_basis,
                                                        const cos::Basis& to_basis) const;

    // Returns the material metric C = I + 2 E
    [[nodiscard]] RightCauchyGreen          right_cauchy_green() const;
};

} // namespace fem
