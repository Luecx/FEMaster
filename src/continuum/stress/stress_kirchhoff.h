/**
 * @file stress_kirchhoff.h
 * @brief Declares the three-dimensional Kirchhoff stress measure.
 *
 * Kirchhoff stress tau = J sigma is the volume-weighted Cauchy stress. It lives
 * in the current configuration, is symmetric, and is the natural stress measure
 * of finite-strain plasticity: for isotropic models its equivalent stress equals
 * that of the Mandel stress. It converts to Cauchy and PK2 stress with the total
 * deformation gradient and to Mandel stress with the elastic part Fe of a
 * multiplicative split.
 *
 * @see stress_kirchhoff.cpp
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../quantity_fwd.h"

#include "stress.h"

namespace fem {

struct CauchyStress;
struct MandelStress;
struct PK2Stress;

/**
 * @brief Kirchhoff stress tau = J sigma in the current configuration.
 *
 * tau is the volume-weighted Cauchy stress, i.e. force per current area times
 * the volume ratio. It is symmetric and the natural spatial stress of
 * finite-strain plasticity, because tau : d is the stress power per reference
 * volume. It converts to Cauchy and PK2 stress with the total deformation
 * gradient and to Mandel stress with the elastic factor Fe.
 */
struct KirchhoffStress : Stress {
    // Constructs a zero Kirchhoff stress
    KirchhoffStress() = default;

    // Constructs from the physical-shear Voigt representation
    explicit KirchhoffStress(const Vec6& voigt);

    // Constructs from a Kirchhoff stress tensor, symmetrized on construction
    explicit KirchhoffStress(const Mat3& tensor);

    // Expresses the Kirchhoff stress in another orthonormal basis
    [[nodiscard]] KirchhoffStress transformed(const cos::Basis& from_basis,
                                              const cos::Basis& to_basis)                            const;

    // Scales to sigma = tau / J
    [[nodiscard]] CauchyStress    to_cauchy(const DeformationGradient<>& deformation_gradient)         const;

    // Pulls back to S = F^-1 tau F^-T
    [[nodiscard]] PK2Stress       to_pk2(const DeformationGradient<>& deformation_gradient)            const;

    // Pulls back to M = Fe^T tau Fe^-T with the elastic deformation gradient
    [[nodiscard]] MandelStress    to_mandel(const DeformationGradient<>& elastic_deformation_gradient) const;
};

} // namespace fem
