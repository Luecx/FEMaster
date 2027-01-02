/**
 * @file strain_green_lagrange.h
 * @brief Declares the three-dimensional Green-Lagrange strain measure.
 *
 * Green-Lagrange strain E = 0.5 * (F^T F - I) is defined in the reference
 * configuration and is work-conjugate to second Piola-Kirchhoff stress. It is
 * the strain measure of every Total-Lagrangian element and material path in
 * FEMaster. Linear analyses use the same measure; linearizing E about F = I
 * recovers the infinitesimal strain, so no separate small-strain type exists.
 *
 * @see strain_green_lagrange.inl
 * @see strain.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "strain.h"

namespace fem::continuum {

/**
 * @brief Symmetric Green-Lagrange strain expressed in a reference basis.
 *
 * Stores total strains as well as their increments or variations in the common
 * engineering-shear Voigt representation of `Strain`. Nonlinear material
 * evaluation requires a total state, while its tangent maps dE to dS.
 * `PK2Stress` supplies the work-conjugate stress representation.
 *
 * @tparam N Number of independent inputs of the derivatives.
 * @tparam Order Highest stored derivative: 0 value, 1 gradient, 2 Hessians.
 */
template<int N, int Order>
struct GreenLagrangeStrain : Strain<N, Order> {
    using Base = Strain<N, Order>;

    // Constructs a zero Green-Lagrange strain
    GreenLagrangeStrain() = default;

    // Constructs from [xx, yy, zz, gamma_yz, gamma_xz, gamma_xy]
    explicit GreenLagrangeStrain(const Vec6& voigt);

    // Constructs from the symmetric Green-Lagrange tensor
    explicit GreenLagrangeStrain(const Mat3& tensor);

    // Expresses the Green-Lagrange strain in another reference basis
    [[nodiscard]] GreenLagrangeStrain        transformed(const cos::Basis& from_basis,
                                                         const cos::Basis& to_basis) const;

    // Checks whether the strain represents a locally invertible deformation,
    // i.e. whether the corresponding metric C = I + 2E is positive definite.
    [[nodiscard]] bool                       is_valid() const;

    // Returns the material metric C = I + 2 E
    [[nodiscard]] RightCauchyGreen<N, Order> right_cauchy_green() const;
};

} // namespace fem::continuum

#include "strain_green_lagrange.inl"
