/**
 * @file stress_kirchhoff.cpp
 * @brief Implements Kirchhoff stress transformations and conversions.
 *
 * The implementation reuses `Stress` storage while preserving the
 * Kirchhoff type across basis transformations, and converts to the Cauchy, PK2
 * and Mandel measures.
 *
 * @see stress_kirchhoff.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "stress_kirchhoff.h"

#include "stress_cauchy.h"
#include "stress_mandel.h"
#include "stress_pk2.h"
#include "../kinematics/deformation_gradient.h"

namespace fem {

// Builds Kirchhoff stress from its physical-shear Voigt vector.
KirchhoffStress::KirchhoffStress(const Vec6& voigt)
    : Stress(voigt) {}

/**
 * @brief Builds Kirchhoff stress from its tensor and stores the symmetric
 * part.
 *
 * tau = J sigma is symmetric because sigma is. Averaging
 * sym(tau) = 0.5 * (tau + tau^T) removes round-off asymmetry.
 *
 * @param tensor Kirchhoff stress tensor; its symmetric part is stored.
 */
KirchhoffStress::KirchhoffStress(const Mat3& tensor)
    : Stress(Mat3(Precision(0.5) * (tensor + tensor.transpose()))) {}

// Rotates the Kirchhoff stress into another orthonormal basis, tau' = R tau R^T.
KirchhoffStress KirchhoffStress::transformed(const cos::Basis& from_basis,
                                             const cos::Basis& to_basis) const {
    return KirchhoffStress(Stress::transformed(from_basis, to_basis).tensor());
}

/**
 * @brief Converts Kirchhoff stress to Cauchy stress.
 *
 *     sigma = tau / J,    J = det(F)
 *
 * The inverse of the volume weighting tau = J sigma.
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @return True stress in the current configuration.
 */
CauchyStress KirchhoffStress::to_cauchy(const DeformationGradient& deformation_gradient) const {
    // Remove the volume weighting from every component
    return CauchyStress(Mat3(tensor_ / deformation_gradient.jacobian()));
}

/**
 * @brief Pulls Kirchhoff stress back to PK2 stress.
 *
 * Inverting tau = F S F^T with F^-1 from the left and F^-T from the right,
 *
 *     S = F^-1 tau F^-T,
 *
 * the exact inverse of `PK2Stress::to_kirchhoff()`.
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @return PK2 stress in the reference configuration.
 */
PK2Stress KirchhoffStress::to_pk2(const DeformationGradient& deformation_gradient) const {
    const Mat3 F_inverse = deformation_gradient.inverse();

    // Pull both indices back, S_IJ = F^-1_Ik tau_kl F^-1_Jl
    return PK2Stress(Mat3(F_inverse * tensor_ * F_inverse.transpose()));
}

/**
 * @brief Converts Kirchhoff stress to Mandel stress.
 *
 * With the multiplicative split F = Fe Fp the Mandel stress lives in the
 * intermediate configuration and is defined as
 *
 *     M = Fe^T tau Fe^-T.
 *
 * It is work-conjugate to the plastic velocity gradient Lp = dFp/dt Fp^-1,
 * i.e. the plastic stress power per reference volume is M : Lp. Writing
 * tau = Fe Se Fe^T shows M = Fe^T Fe Se = Ce Se. M is in general not
 * symmetric and is therefore stored as supplied. For the total gradient
 * (Fp = I) the same formula gives the Mandel stress of the reference
 * configuration.
 *
 * @param elastic_deformation_gradient Elastic deformation gradient Fe of the multiplicative split F = Fe Fp.
 * @return Mandel stress in the intermediate configuration.
 */
MandelStress KirchhoffStress::to_mandel(const DeformationGradient& elastic_deformation_gradient) const {
    const Mat3& Fe         = elastic_deformation_gradient.tensor();
    const Mat3  Fe_inverse = elastic_deformation_gradient.inverse();

    // Pull the first index back with Fe^T and the second with Fe^-T,
    // M_IJ = Fe_kI tau_kl Fe^-1_Jl
    return MandelStress(Mat3(Fe.transpose() * tensor_ * Fe_inverse.transpose()));
}

} // namespace fem
