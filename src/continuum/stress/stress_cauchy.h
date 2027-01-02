/**
 * @file stress_cauchy.h
 * @brief Declares the three-dimensional Cauchy stress measure.
 *
 * Cauchy stress is defined in the current configuration and represents true
 * force per current area. Output paths obtain it by pushing forward PK2 stress;
 * it can be converted to Kirchhoff stress or pulled back to PK2 stress with the
 * deformation gradient of the current state.
 *
 * @see stress_cauchy.cpp
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../quantity_fwd.h"

#include "stress.h"

namespace fem {

struct KirchhoffStress;
struct PK2Stress;

/**
 * @brief Cauchy (true) stress in the current configuration.
 *
 * sigma is force per current area and symmetric by the balance of angular
 * momentum. It is the output stress measure of FEMaster and is obtained from
 * PK2 stress by push-forward. Conversions to Kirchhoff and PK2 stress require
 * the deformation gradient of the current state.
 */
struct CauchyStress : Stress {
    // Constructs a zero Cauchy stress
    CauchyStress() = default;

    // Constructs from the physical-shear Voigt representation
    explicit CauchyStress(const Vec6& voigt);

    // Constructs from a Cauchy stress tensor, symmetrized on construction
    explicit CauchyStress(const Mat3& tensor);

    // Expresses the Cauchy stress in another orthonormal basis
    [[nodiscard]] CauchyStress    transformed(const cos::Basis& from_basis,
                                              const cos::Basis& to_basis)                       const;

    // Scales to tau = J sigma
    [[nodiscard]] KirchhoffStress to_kirchhoff(const DeformationGradient<>& deformation_gradient) const;

    // Pulls back to S = J F^-1 sigma F^-T
    [[nodiscard]] PK2Stress       to_pk2(const DeformationGradient<>& deformation_gradient)       const;
};

} // namespace fem
