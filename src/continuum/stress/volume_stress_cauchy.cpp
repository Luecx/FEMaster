/**
 * @file volume_stress_cauchy.cpp
 * @brief Implements Cauchy stress transformations and conversions.
 *
 * The implementation reuses `VolumeStress` storage while preserving the spatial
 * Cauchy-stress type across basis transformations, and converts to the
 * Kirchhoff and PK2 measures with the deformation gradient of the current state.
 *
 * @see volume_stress_cauchy.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#include "volume_stress_cauchy.h"

#include "volume_stress_kirchhoff.h"
#include "volume_stress_pk2.h"
#include "../kinematics/deformation_gradient.h"

namespace fem {

// Build the symmetric tensor from its physical-shear Voigt vector
VolumeStressCauchy::VolumeStressCauchy(const Vec6& voigt)
    : VolumeStress(voigt) {}

// Symmetrize on construction; every Cauchy stress is symmetric by definition
VolumeStressCauchy::VolumeStressCauchy(const Mat3& tensor)
    : VolumeStress(Mat3(Precision(0.5) * (tensor + tensor.transpose()))) {}

// Rotate spatial stress without losing its Cauchy-stress type
VolumeStressCauchy VolumeStressCauchy::transformed(const cos::Basis& from_basis,
                                                   const cos::Basis& to_basis) const {
    return VolumeStressCauchy(VolumeStress::transformed(from_basis, to_basis).tensor());
}

/**
 * @brief Converts Cauchy stress to Kirchhoff stress.
 *
 *     tau = J sigma,    J = det(F)
 *
 * Both measures live in the current configuration; only the volume weighting
 * differs, so the conversion is a scalar scaling of the stored components.
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @return Kirchhoff stress in the current configuration.
 */
VolumeStressKirchhoff VolumeStressCauchy::to_kirchhoff(const DeformationGradient& deformation_gradient) const {
    // Weight the true stress with the local volume ratio
    return VolumeStressKirchhoff(Mat3(deformation_gradient.jacobian() * tensor_));
}

/**
 * @brief Pulls Cauchy stress back to PK2 stress.
 *
 *     S = J F^-1 sigma F^-T
 *
 * This is the exact inverse of `VolumeStressPK2::to_cauchy()`.
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @return PK2 stress in the reference configuration.
 */
VolumeStressPK2 VolumeStressCauchy::to_pk2(const DeformationGradient& deformation_gradient) const {
    const Mat3      F_inverse   = deformation_gradient.inverse();
    const Precision determinant = deformation_gradient.jacobian();

    // Pull both stress indices back and restore the reference volume weighting
    const Mat3 pk2 = determinant * F_inverse * tensor() * F_inverse.transpose();

    return VolumeStressPK2(pk2);
}

} // namespace fem
