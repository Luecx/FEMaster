/**
 * @file volume_stress_cauchy.h
 * @brief Declares the three-dimensional Cauchy stress measure.
 *
 * Cauchy stress is defined in the current configuration and represents true
 * force per current area. Output paths obtain it by pushing forward PK2 stress;
 * it can be converted to Kirchhoff stress or pulled back to PK2 stress with the
 * deformation gradient of the current state.
 *
 * @see volume_stress_cauchy.cpp
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#pragma once

#include "volume_stress.h"

namespace fem {

struct DeformationGradient;
struct VolumeStressKirchhoff;
struct VolumeStressPK2;

// Spatial true stress defined in the current configuration
struct VolumeStressCauchy : VolumeStress {
    // Constructs a zero Cauchy stress
    VolumeStressCauchy() = default;

    // Constructs from the physical-shear Voigt representation
    explicit VolumeStressCauchy(const Vec6& voigt);

    // Constructs from a Cauchy stress tensor, symmetrized on construction
    explicit VolumeStressCauchy(const Mat3& tensor);

    // Expresses the Cauchy stress in another orthonormal basis
    [[nodiscard]] VolumeStressCauchy    transformed(const cos::Basis& from_basis,
                                                    const cos::Basis& to_basis) const;

    // Scales to tau = J sigma
    [[nodiscard]] VolumeStressKirchhoff to_kirchhoff(const DeformationGradient& deformation_gradient) const;

    // Pulls back to S = J F^-1 sigma F^-T
    [[nodiscard]] VolumeStressPK2       to_pk2(const DeformationGradient& deformation_gradient)       const;
};

} // namespace fem
