/**
 * @file stress_pk2.cpp
 * @brief Implements PK2 stress transformations and conversions.
 *
 * PK2 components can be rotated between reference bases, pushed forward to the
 * spatial Cauchy and Kirchhoff measures, converted to Mandel stress and pulled
 * back through a further deformation gradient. Symmetric results are
 * symmetrized by the constructor of the target measure, so round-off asymmetry
 * of the tensor products is averaged out in one place.
 *
 * @see stress_pk2.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "stress_pk2.h"

#include "stress_kirchhoff.h"
#include "stress_mandel.h"
#include "../kinematics/cauchy_green_right.h"
#include "../kinematics/deformation_gradient.h"

namespace fem {

// Builds PK2 stress from its physical-shear Voigt vector.
PK2Stress::PK2Stress(const Vec6& voigt)
    : Stress(voigt) {}

/**
 * @brief Builds PK2 stress from its tensor and stores the symmetric part.
 *
 * S = F^-1 tau F^-T inherits the symmetry of the Kirchhoff stress, so every
 * admissible PK2 tensor is symmetric. Averaging sym(S) = 0.5 * (S + S^T) here
 * removes the round-off asymmetry of all tensor products that produce S.
 *
 * @param tensor PK2 stress tensor; its symmetric part is stored.
 */
PK2Stress::PK2Stress(const Mat3& tensor)
    : Stress(Mat3(Precision(0.5) * (tensor + tensor.transpose()))) {}

// Rotates the PK2 stress into another reference basis, S' = R S R^T.
PK2Stress PK2Stress::transformed(const cos::Basis& from_basis,
                                 const cos::Basis& to_basis) const {
    return PK2Stress(Stress::transformed(from_basis, to_basis).tensor());
}

/**
 * @brief Pushes PK2 stress forward to Cauchy stress.
 *
 * The force on a current area element is the same whether it is expressed with
 * Cauchy stress on the current area or with PK1 stress P = F S on the reference
 * area. Nanson's formula da n = J F^-T dA N links both areas, which gives
 *
 *     sigma = J^-1 P F^T = J^-1 F S F^T,    J = det(F).
 *
 * F maps both stress indices from reference onto current line elements, and
 * the division by J converts force per reference volume into force per current
 * volume.
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @return True stress in the current configuration.
 */
CauchyStress PK2Stress::to_cauchy(const DeformationGradient& deformation_gradient) const {
    const Mat3&     F           = deformation_gradient.tensor();
    const Precision determinant = deformation_gradient.jacobian();

    // Push both indices forward, sigma_ij = F_iK S_KL F_jL / J
    return CauchyStress(Mat3(F * tensor_ * F.transpose() / determinant));
}

/**
 * @brief Directional derivative of the Cauchy stress.
 *
 * sigma = J^-1 F S F^T depends on the deformation through F and J = det(F) and
 * on the material response through S. For increments dF and dS the product
 * rule gives
 *
 *     d sigma = J^-1 (dF S F^T + F dS F^T + F S dF^T) + d(J^-1) F S F^T.
 *
 * Jacobi's formula for the derivative of a determinant,
 *
 *     dJ = J tr(F^-1 dF)    =>    d(J^-1) = -J^-2 dJ = -J^-1 tr(F^-1 dF),
 *
 * turns the last term into -tr(F^-1 dF) sigma:
 *
 *     d sigma = J^-1 (dF S F^T + F dS F^T + F S dF^T) - tr(F^-1 dF) sigma.
 *
 * Linearized stress recovery uses dS = D dE with dE = sym(F^T dF), so the
 * increment continues sigma consistently to first order in the displacement.
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @param deformation_increment Increment dF of the deformation gradient.
 * @param stress_increment PK2 stress increment dS in the same basis as this stress, typically D dE.
 * @return Cauchy stress increment d sigma in the current configuration.
 */
CauchyStress PK2Stress::cauchy_increment(const DeformationGradient& deformation_gradient,
                                         const Mat3&                deformation_increment,
                                         const PK2Stress&           stress_increment) const {
    const Mat3&     F           = deformation_gradient.tensor();
    const Mat3&     dF          = deformation_increment;
    const Mat3&     S           = tensor_;
    const Mat3&     dS          = stress_increment.tensor();
    const Precision determinant = deformation_gradient.jacobian();

    // Base Cauchy stress sigma = J^-1 F S F^T, needed by the volume term
    const Mat3 sigma = F * S * F.transpose() / determinant;

    // Product rule on F S F^T: both F factors and S vary
    const Mat3 push_forward_increment = dF * S * F.transpose()
                                      + F  * dS * F.transpose()
                                      + F  * S * dF.transpose();

    // Relative volume change dJ / J = tr(F^-1 dF) from Jacobi's formula
    const Precision volume_increment = (deformation_gradient.inverse() * dF).trace();

    return CauchyStress(Mat3(push_forward_increment / determinant - volume_increment * sigma));
}

/**
 * @brief Pushes PK2 stress forward to Kirchhoff stress.
 *
 * Kirchhoff stress is Cauchy stress weighted with the volume ratio,
 *
 *     tau = J sigma = F S F^T,
 *
 * so it is the plain push-forward of S without volume scaling. It is the
 * natural spatial stress of finite-strain plasticity because tau : d equals the
 * stress power per reference volume.
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @return Kirchhoff stress in the current configuration.
 */
KirchhoffStress PK2Stress::to_kirchhoff(const DeformationGradient& deformation_gradient) const {
    const Mat3& F = deformation_gradient.tensor();

    // Push both indices forward, tau_ij = F_iK S_KL F_jL
    return KirchhoffStress(Mat3(F * tensor_ * F.transpose()));
}

/**
 * @brief Converts PK2 stress to Mandel stress.
 *
 * Mandel stress is the Kirchhoff stress with its first index pulled back with
 * F^T and its second with F^-T. Inserting tau = F S F^T,
 *
 *     M = F^T tau F^-T = F^T F S F^T F^-T = C S.
 *
 * C must be the metric of the configuration S lives in: for the total
 * deformation C = F^T F, for the intermediate configuration of F = Fe Fp the
 * elastic metric Ce = Fe^T Fe with the intermediate PK2 stress Se. C S is in
 * general not symmetric, so it is not symmetrized here.
 *
 * @param right_cauchy_green Metric C of the configuration in which the stress is defined (Ce for the intermediate configuration).
 * @return Mandel stress of the same configuration.
 */
MandelStress PK2Stress::to_mandel(const RightCauchyGreen& right_cauchy_green) const {
    // Contract the metric with the stress, M_IJ = C_IK S_KJ
    return MandelStress(Mat3(right_cauchy_green.tensor() * tensor_));
}

/**
 * @brief Pulls PK2 stress back through a further deformation gradient.
 *
 * Let F map configuration 0 onto configuration 1, and S_1 be a PK2 stress on
 * configuration 1. Its Kirchhoff stress in the current configuration is
 * tau = F_1 S_1 F_1^T with the remaining mapping F_1. Expressed on
 * configuration 0 with the total mapping F_1 F, the same tau requires
 *
 *     tau = (F_1 F) S_0 (F_1 F)^T    =>    S_0 = F^-1 S_1 F^-T.
 *
 * In finite plasticity this maps the intermediate stress Se with F = Fp onto
 * the reference PK2 stress S = Fp^-1 Se Fp^-T.
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @return PK2 stress in the reference configuration of F.
 */
PK2Stress PK2Stress::pull_back(const DeformationGradient& deformation_gradient) const {
    const Mat3 F_inverse = deformation_gradient.inverse();

    // Pull both indices back, S0_IJ = F^-1_Ik S_kl F^-1_Jl
    return PK2Stress(Mat3(F_inverse * tensor_ * F_inverse.transpose()));
}

} // namespace fem
