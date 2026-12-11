/**
 * @file stress_cauchy.cpp
 * @brief Implements Cauchy stress transformations and conversions.
 *
 * The implementation reuses `Stress` storage while preserving the spatial
 * Cauchy-stress type across basis transformations, and converts to the
 * Kirchhoff and PK2 measures with the deformation gradient of the current state.
 *
 * @see stress_cauchy.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "stress_cauchy.h"

#include "stress_kirchhoff.h"
#include "stress_pk2.h"
#include "../kinematics/deformation_gradient.h"

namespace fem {

// Builds Cauchy stress from its physical-shear Voigt vector.
CauchyStress::CauchyStress(const Vec6& voigt)
    : Stress(voigt) {}

/**
 * @brief Builds Cauchy stress from its tensor and stores the symmetric part.
 *
 * The balance of angular momentum requires sigma = sigma^T. Averaging
 * sym(sigma) = 0.5 * (sigma + sigma^T) removes the round-off asymmetry of the
 * tensor products that produce sigma.
 *
 * @param tensor Cauchy stress tensor; its symmetric part is stored.
 */
CauchyStress::CauchyStress(const Mat3& tensor)
    : Stress(Mat3(Precision(0.5) * (tensor + tensor.transpose()))) {}

// Rotates the Cauchy stress into another orthonormal basis, sigma' = R sigma R^T.
CauchyStress CauchyStress::transformed(const cos::Basis& from_basis,
                                       const cos::Basis& to_basis) const {
    return CauchyStress(Stress::transformed(from_basis, to_basis).tensor());
}

/**
 * @brief Converts Cauchy stress to Kirchhoff stress.
 *
 *     tau = J sigma,    J = det(F)
 *
 * Both measures live in the current configuration; Kirchhoff stress only
 * weights the true stress with the volume change, so the conversion is a
 * scalar scaling of every component.
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @return Kirchhoff stress in the current configuration.
 */
KirchhoffStress CauchyStress::to_kirchhoff(const DeformationGradient& deformation_gradient) const {
    // Weight the true stress with the local volume ratio
    return KirchhoffStress(Mat3(deformation_gradient.jacobian() * tensor_));
}

/**
 * @brief Pulls Cauchy stress back to PK2 stress.
 *
 * Inverting sigma = J^-1 F S F^T by multiplying with F^-1 from the left and
 * F^-T from the right gives
 *
 *     S = J F^-1 sigma F^-T,
 *
 * the exact inverse of `PK2Stress::to_cauchy()`.
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @return PK2 stress in the reference configuration.
 */
PK2Stress CauchyStress::to_pk2(const DeformationGradient& deformation_gradient) const {
    const Mat3      F_inverse   = deformation_gradient.inverse();
    const Precision determinant = deformation_gradient.jacobian();

    // Pull both indices back and restore the reference volume weighting,
    // S_IJ = J F^-1_Ik sigma_kl F^-1_Jl
    return PK2Stress(Mat3(determinant * F_inverse * tensor_ * F_inverse.transpose()));
}

} // namespace fem
