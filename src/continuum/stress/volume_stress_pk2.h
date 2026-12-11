/**
 * @file volume_stress_pk2.h
 * @brief Declares the three-dimensional second Piola-Kirchhoff stress measure.
 *
 * PK2 stress is defined in the reference configuration and is energetically
 * conjugate to Green-Lagrange strain. The type can be transformed between
 * material bases, pushed forward to Cauchy or Kirchhoff stress, converted to
 * Mandel stress with the material metric, and pulled back through a further
 * deformation gradient, for example from the intermediate configuration of a
 * multiplicative split to the reference configuration.
 *
 * @see volume_stress_pk2.cpp
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#pragma once

#include "volume_stress.h"
#include "volume_stress_cauchy.h"

namespace fem {

struct DeformationGradient;
struct RightCauchyGreen;
struct VolumeStressKirchhoff;
struct VolumeStressMandel;

// Material stress defined in the reference configuration
struct VolumeStressPK2 : VolumeStress {
    // Constructs a zero PK2 stress
    VolumeStressPK2() = default;

    // Constructs from the physical-shear Voigt representation
    explicit VolumeStressPK2(const Vec6& voigt);

    // Constructs from a PK2 stress tensor, symmetrized on construction
    explicit VolumeStressPK2(const Mat3& tensor);

    // Expresses the PK2 stress in another reference basis
    [[nodiscard]] VolumeStressPK2       transformed(const cos::Basis& from_basis,
                                                    const cos::Basis& to_basis) const;

    // Pushes forward to sigma = F S F^T / J
    [[nodiscard]] VolumeStressCauchy    to_cauchy(const DeformationGradient& deformation_gradient)    const;

    // Pushes forward to tau = F S F^T
    [[nodiscard]] VolumeStressKirchhoff to_kirchhoff(const DeformationGradient& deformation_gradient) const;

    // Converts to M = C S using the metric of the configuration S is defined in
    [[nodiscard]] VolumeStressMandel    to_mandel(const RightCauchyGreen& right_cauchy_green)         const;

    // Pulls back through a further mapping, S_0 = F^-1 S F^-T
    [[nodiscard]] VolumeStressPK2       pull_back(const DeformationGradient& deformation_gradient)    const;
};

} // namespace fem
