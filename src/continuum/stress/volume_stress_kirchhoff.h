/**
 * @file volume_stress_kirchhoff.h
 * @brief Declares the three-dimensional Kirchhoff stress measure.
 *
 * Kirchhoff stress tau = J sigma is the volume-weighted Cauchy stress. It lives
 * in the current configuration, is symmetric, and is the natural stress measure
 * of finite-strain plasticity: for isotropic models its equivalent stress equals
 * that of the Mandel stress. It converts to Cauchy and PK2 stress with the total
 * deformation gradient and to Mandel stress with the elastic part Fe of a
 * multiplicative split.
 *
 * @see volume_stress_kirchhoff.cpp
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#pragma once

#include "volume_stress.h"

namespace fem {

struct DeformationGradient;
struct VolumeStressCauchy;
struct VolumeStressMandel;
struct VolumeStressPK2;

// Volume-weighted spatial stress defined in the current configuration
struct VolumeStressKirchhoff : VolumeStress {
    // Constructs a zero Kirchhoff stress
    VolumeStressKirchhoff() = default;

    // Constructs from the physical-shear Voigt representation
    explicit VolumeStressKirchhoff(const Vec6& voigt);

    // Constructs from a Kirchhoff stress tensor, symmetrized on construction
    explicit VolumeStressKirchhoff(const Mat3& tensor);

    // Expresses the Kirchhoff stress in another orthonormal basis
    [[nodiscard]] VolumeStressKirchhoff transformed(const cos::Basis& from_basis,
                                                    const cos::Basis& to_basis) const;

    // Scales to sigma = tau / J
    [[nodiscard]] VolumeStressCauchy    to_cauchy(const DeformationGradient& deformation_gradient)         const;

    // Pulls back to S = F^-1 tau F^-T
    [[nodiscard]] VolumeStressPK2       to_pk2(const DeformationGradient& deformation_gradient)            const;

    // Pulls back to M = Fe^T tau Fe^-T with the elastic deformation gradient
    [[nodiscard]] VolumeStressMandel    to_mandel(const DeformationGradient& elastic_deformation_gradient) const;
};

} // namespace fem
