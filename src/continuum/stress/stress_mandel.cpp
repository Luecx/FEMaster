/**
 * @file stress_mandel.cpp
 * @brief Implements Mandel stress invariants and conversions.
 *
 * The deviator and equivalent stress are written exactly as the J2 return map
 * uses them. Conversions back to Kirchhoff and PK2 stress are the inverses of
 * `KirchhoffStress::to_mandel()` and `PK2Stress::to_mandel()`.
 *
 * @see stress_mandel.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "stress_mandel.h"

#include "stress_kirchhoff.h"
#include "stress_pk2.h"
#include "../kinematics/cauchy_green_right.h"
#include "../kinematics/deformation_gradient.h"

#include <algorithm>
#include <cmath>

namespace fem {

// Starts from the stress-free state.
MandelStress::MandelStress()
    : Quantity(StaticVector<9>::Zero()) {}

/**
 * @brief Reconstructs the full Mandel stress tensor.
 *
 * The nine components are stored column by column, M_ij = value(3j + i). The
 * result is a copy; writing to it does not change the stored stress.
 *
 * @return Full, generally non-symmetric tensor M.
 */
Mat3 MandelStress::tensor() const {
    return Eigen::Map<const Mat3>(value.data());
}

// Stores the supplied Mandel stress unchanged; M is in general not symmetric.
MandelStress::MandelStress(const Mat3& tensor)
    : Quantity(Eigen::Map<const StaticVector<9>>(tensor.data())) {}

/**
 * @brief Rotates the Mandel stress into another orthonormal basis, M' = R M
 * R^T.
 *
 * The rotation acts on the full tensor, so no symmetry is assumed.
 *
 * @param from_basis Orthonormal source basis, basis vectors as columns in global coordinates.
 * @param to_basis Orthonormal target basis, basis vectors as columns in global coordinates.
 * @return Mandel stress in the target basis.
 */
MandelStress MandelStress::transformed(const cos::Basis& from_basis,
                                       const cos::Basis& to_basis) const {
    const Mat3 R = to_basis.transpose() * from_basis;
    return MandelStress(Mat3(R * tensor() * R.transpose()));
}

/**
 * @brief Symmetric part of the Mandel stress.
 *
 *     sym(M) = 0.5 * (M + M^T)
 *
 * With M = Ce Se, isotropic elasticity makes Se an isotropic function of Ce.
 * Both then share their eigenvectors and commute, Ce Se = Se Ce, so
 * M^T = Se Ce = Ce Se = M is symmetric analytically. The symmetric part removes
 * the round-off asymmetry of the product before yield and flow are evaluated.
 *
 * @return Symmetric part of the stored tensor.
 */
MandelStress MandelStress::symmetric() const {
    return MandelStress(Mat3(Precision(0.5) * (tensor() + tensor().transpose())));
}

/**
 * @brief Deviatoric part of the Mandel stress.
 *
 *     dev(M) = M - tr(M) / 3 I
 *
 * The hydrostatic part tr(M) / 3 does not drive plastic flow in pressure
 * insensitive (J2) plasticity, so yield function and flow direction depend on
 * the deviator only. tr(dev(M)) = 0 by construction.
 *
 * @return Trace-free part of the stored tensor.
 */
Mat3 MandelStress::deviator() const {
    // Subtract the mean stress tr(M) / 3 from every diagonal entry
    const Mat3 M = tensor();
    return M - (M.trace() / Precision(3)) * Mat3::Identity();
}

/**
 * @brief J2 (von Mises) equivalent stress of the Mandel stress.
 *
 *     q = sqrt(3/2 dev(M) : dev(M))
 *
 * The factor 3/2 normalizes q so that a uniaxial stress state M = s e1 (x) e1
 * gives q = |s|: dev(M) = s diag(2/3, -1/3, -1/3) and
 * dev(M) : dev(M) = s^2 (4/9 + 1/9 + 1/9) = 2/3 s^2.
 * The double contraction A : A = sum_ij A_ij A_ij runs over all nine
 * components, so the definition remains valid for non-symmetric M.
 *
 * @return Von Mises equivalent stress in the intermediate configuration.
 */
Precision MandelStress::equivalent() const {
    const Mat3 deviatoric = deviator();

    // Double contraction dev(M) : dev(M), component by component
    const Precision contraction = (deviatoric.array() * deviatoric.array()).sum();

    // Clamp the radicand at zero against round-off before taking the root
    return std::sqrt(std::max(Precision(0), Precision(1.5) * contraction));
}

/**
 * @brief Pushes Mandel stress forward to Kirchhoff stress.
 *
 * Inverting M = Fe^T tau Fe^-T with Fe^-T from the left and Fe^T from the right,
 *
 *     tau = Fe^-T M Fe^T,
 *
 * the exact inverse of `KirchhoffStress::to_mandel()`. The result is symmetric
 * analytically; the Kirchhoff constructor removes round-off asymmetry.
 *
 * @param elastic_deformation_gradient Elastic deformation gradient Fe of the multiplicative split F = Fe Fp.
 * @return Kirchhoff stress in the current configuration.
 */
KirchhoffStress MandelStress::to_kirchhoff(const DeformationGradient& elastic_deformation_gradient) const {
    const Mat3& Fe         = elastic_deformation_gradient.tensor();
    const Mat3  Fe_inverse = elastic_deformation_gradient.inverse();

    // Undo the pull-back of both indices, tau_ij = Fe^-1_Ki M_KL Fe_jL
    return KirchhoffStress(Mat3(Fe_inverse.transpose() * tensor() * Fe.transpose()));
}

/**
 * @brief Converts Mandel stress to PK2 stress.
 *
 * Inverting M = C S with C^-1 from the left,
 *
 *     S = C^-1 M,
 *
 * the exact inverse of `PK2Stress::to_mandel()`. C must be the metric of the
 * configuration M lives in, i.e. Ce for the intermediate configuration. The
 * PK2 constructor removes round-off asymmetry.
 *
 * @param right_cauchy_green Metric C of the configuration in which the stress is defined (Ce for the intermediate configuration).
 * @return PK2 stress of the same configuration.
 */
PK2Stress MandelStress::to_pk2(const RightCauchyGreen& right_cauchy_green) const {
    // Remove the metric contraction, S_IJ = C^-1_IK M_KJ
    return PK2Stress(Mat3(right_cauchy_green.inverse() * tensor()));
}

} // namespace fem
