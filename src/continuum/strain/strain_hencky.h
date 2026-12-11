/**
 * @file strain_hencky.h
 * @brief Declares the three-dimensional Hencky (logarithmic) strain measure.
 *
 * Hencky strain H = 0.5 * ln(C) = ln(U) is defined in the reference
 * configuration. It is additive for coaxial stretches and splits exactly into a
 * volumetric part tr(H) = ln(J) and a deviatoric part, which makes it the natural
 * measure for finite-strain plasticity and damage formulated with
 * small-strain-like algebra. Like Green-Lagrange strain it linearizes about
 * F = I to the infinitesimal strain.
 *
 * @see strain_hencky.cpp
 * @see strain.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "strain.h"

namespace fem {

struct RightCauchyGreen;

/**
 * @brief Symmetric Hencky strain expressed in a reference basis.
 *
 * Stores total logarithmic strains in the common engineering-shear Voigt
 * representation of `Strain`. Construction from a deformation state goes
 * through `RightCauchyGreen::hencky()`, which evaluates the matrix logarithm.
 */
struct HenckyStrain : Strain {
    // Constructs a zero Hencky strain
    HenckyStrain() = default;

    // Constructs from [xx, yy, zz, gamma_yz, gamma_xz, gamma_xy]
    explicit HenckyStrain(const Vec6& voigt);

    // Constructs from the symmetric Hencky tensor
    explicit HenckyStrain(const Mat3& tensor);

    // Expresses the Hencky strain in another reference basis
    [[nodiscard]] HenckyStrain     transformed(const cos::Basis& from_basis,
                                               const cos::Basis& to_basis) const;

    // Returns the trace-free logarithmic strain
    [[nodiscard]] HenckyStrain     deviator()           const;

    // Returns the volumetric logarithmic strain tr(H) = ln(J)
    [[nodiscard]] Precision        volumetric()         const;

    // Returns the material metric C = exp(2 H)
    [[nodiscard]] RightCauchyGreen right_cauchy_green() const;
};

} // namespace fem
