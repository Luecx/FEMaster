/**
 * @file volume_stress_kirchhoff.cpp
 * @brief Implements Kirchhoff stress transformations and conversions.
 *
 * The implementation reuses `VolumeStress` storage while preserving the
 * Kirchhoff type across basis transformations, and converts to the Cauchy, PK2
 * and Mandel measures.
 *
 * @see volume_stress_kirchhoff.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#include "volume_stress_kirchhoff.h"

#include "volume_stress_cauchy.h"
#include "volume_stress_mandel.h"
#include "volume_stress_pk2.h"
#include "../kinematics/deformation_gradient.h"

namespace fem {

// Build the symmetric tensor from its physical-shear Voigt vector
VolumeStressKirchhoff::VolumeStressKirchhoff(const Vec6& voigt)
    : VolumeStress(voigt) {}

// Symmetrize on construction; every Kirchhoff stress is symmetric by definition
VolumeStressKirchhoff::VolumeStressKirchhoff(const Mat3& tensor)
    : VolumeStress(Mat3(Precision(0.5) * (tensor + tensor.transpose()))) {}

// Rotate spatial stress without losing its Kirchhoff-stress type
VolumeStressKirchhoff VolumeStressKirchhoff::transformed(const cos::Basis& from_basis,
                                                         const cos::Basis& to_basis) const {
    return VolumeStressKirchhoff(VolumeStress::transformed(from_basis, to_basis).tensor());
}

/**
 * @brief Converts Kirchhoff stress to Cauchy stress.
 *
 *     sigma = tau / J,    J = det(F)
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @return True stress in the current configuration.
 */
VolumeStressCauchy VolumeStressKirchhoff::to_cauchy(const DeformationGradient& deformation_gradient) const {
    // Remove the volume weighting from the stored components
    return VolumeStressCauchy(Mat3(tensor_ / deformation_gradient.jacobian()));
}

/**
 * @brief Pulls Kirchhoff stress back to PK2 stress.
 *
 *     S = F^-1 tau F^-T
 *
 * This is the exact inverse of `VolumeStressPK2::to_kirchhoff()`.
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @return PK2 stress in the reference configuration.
 */
VolumeStressPK2 VolumeStressKirchhoff::to_pk2(const DeformationGradient& deformation_gradient) const {
    const Mat3 F_inverse = deformation_gradient.inverse();

    // Pull both stress indices back with the inverse mapping
    const Mat3 pk2 = F_inverse * tensor() * F_inverse.transpose();

    return VolumeStressPK2(pk2);
}

/**
 * @brief Converts Kirchhoff stress to Mandel stress.
 *
 *     M = Fe^T tau Fe^-T
 *
 * Fe is the elastic part of the multiplicative split F = Fe Fp, so M lives in
 * the intermediate configuration. For the total gradient (Fp = I) the same
 * formula gives the Mandel stress of the reference configuration. M is in
 * general not symmetric and is therefore not symmetrized.
 *
 * @param elastic_deformation_gradient Elastic deformation gradient Fe.
 * @return Mandel stress in the intermediate configuration.
 */
VolumeStressMandel VolumeStressKirchhoff::to_mandel(const DeformationGradient& elastic_deformation_gradient) const {
    const Mat3& Fe         = elastic_deformation_gradient.tensor();
    const Mat3  Fe_inverse = elastic_deformation_gradient.inverse();

    // Contract the first index with Fe^T and the second with Fe^-T
    return VolumeStressMandel(Mat3(Fe.transpose() * tensor() * Fe_inverse.transpose()));
}

} // namespace fem
