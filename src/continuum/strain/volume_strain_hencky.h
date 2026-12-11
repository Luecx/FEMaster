/**
 * @file volume_strain_hencky.h
 * @brief Declares the three-dimensional Hencky (logarithmic) strain measure.
 *
 * Hencky strain H = 0.5 * ln(C) = ln(U) is defined in the reference
 * configuration. It is additive for coaxial stretches and splits exactly into a
 * volumetric part tr(H) = ln(J) and a deviatoric part, which makes it the natural
 * measure for finite-strain plasticity and damage formulated with
 * small-strain-like algebra. Like Green-Lagrange strain it linearizes about
 * F = I to the infinitesimal strain.
 *
 * @see volume_strain_hencky.cpp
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
 * @brief Symmetric Hencky strain expressed in a reference basis.
 *
 * Stores total logarithmic strains in the common engineering-shear Voigt
 * representation of `VolumeStrain`. Construction from a deformation state goes
 * through `RightCauchyGreen::hencky()`, which evaluates the matrix logarithm.
 */
struct VolumeStrainHencky : VolumeStrain {
    // Constructs a zero Hencky strain
    VolumeStrainHencky() = default;

    // Constructs from [xx, yy, zz, gamma_yz, gamma_xz, gamma_xy]
    explicit VolumeStrainHencky(const Vec6& voigt);

    // Constructs from the symmetric Hencky tensor
    explicit VolumeStrainHencky(const Mat3& tensor);

    // Expresses the Hencky strain in another reference basis
    [[nodiscard]] VolumeStrainHencky transformed(const cos::Basis& from_basis,
                                                 const cos::Basis& to_basis) const;

    // Returns the trace-free logarithmic strain
    [[nodiscard]] VolumeStrainHencky deviator()           const;

    // Returns the volumetric logarithmic strain tr(H) = ln(J)
    [[nodiscard]] Precision          volumetric()         const;

    // Returns the material metric C = exp(2 H)
    [[nodiscard]] RightCauchyGreen   right_cauchy_green() const;
};

} // namespace fem
