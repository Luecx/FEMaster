/**
 * @file strain_hencky.cpp
 * @brief Implements construction and conversion of Hencky strain.
 *
 * The implementation reuses the engineering-shear storage of `Strain`
 * while preserving the Hencky type across basis transformations, and provides
 * the inverse map back to the right Cauchy-Green metric through the spectral
 * matrix exponential.
 *
 * @see strain_hencky.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "strain_hencky.h"

#include "../../core/logging.h"
#include "../kinematics/cauchy_green_right.h"

#include <Eigen/Eigenvalues>

#include <cmath>

namespace fem {

// Builds Hencky strain from its engineering-shear Voigt vector.
HenckyStrain::HenckyStrain(const Vec6& voigt)
    : Strain(voigt) {}

// Builds Hencky strain from its tensor, symmetrized by the base.
HenckyStrain::HenckyStrain(const Mat3& tensor)
    : Strain(tensor) {}

/**
 * @brief Rotates the strain into another reference basis, H' = R H R^T, and
 * keeps the Hencky type.
 *
 * Because the matrix logarithm commutes with rotations, ln(R C R^T) = R ln(C)
 * R^T, rotating H is the same as taking the logarithm of the rotated metric.
 *
 * @param from_basis Orthonormal source basis, basis vectors as columns in global coordinates.
 * @param to_basis Orthonormal target basis, basis vectors as columns in global coordinates.
 * @return Hencky strain in the target basis.
 */
HenckyStrain HenckyStrain::transformed(const cos::Basis& from_basis,
                                       const cos::Basis& to_basis) const {
    return HenckyStrain(Strain::transformed(from_basis, to_basis).tensor());
}

/**
 * @brief Recovers the material metric from Hencky strain.
 *
 * From H = 0.5 * ln(C) follows C = exp(2 H), the exact inverse of
 * `RightCauchyGreen::hencky()`. H is symmetric, so the matrix exponential is
 * evaluated spectrally with the principal logarithmic strains h_i = ln(lambda_i):
 *
 *     H = Q diag(h_i) Q^T    =>    C = Q diag(exp(2 h_i)) Q^T = Q diag(lambda_i^2) Q^T.
 *
 * Unlike Green-Lagrange strain, every finite H is admissible: exp(2 h_i) > 0
 * always yields a symmetric positive-definite metric.
 *
 * @return Material metric C in the same reference basis as the strain.
 */
RightCauchyGreen HenckyStrain::right_cauchy_green() const {
    // Decompose the symmetric logarithmic strain into principal values h_i and
    // orthonormal principal directions Q
    Eigen::SelfAdjointEigenSolver<Mat3> solver(tensor());
    logging::error(solver.info() == Eigen::Success,
        "HenckyStrain: eigendecomposition failed during metric reconstruction");

    // Squared principal stretches lambda_i^2 = exp(2 h_i)
    const Vec3 eigenvalues = solver.eigenvalues();

    Vec3 metric_eigenvalues;
    metric_eigenvalues(0) = std::exp(Precision(2) * eigenvalues(0));
    metric_eigenvalues(1) = std::exp(Precision(2) * eigenvalues(1));
    metric_eigenvalues(2) = std::exp(Precision(2) * eigenvalues(2));

    // Rotate the principal metric values back into the reference basis:
    // C = Q diag(lambda_i^2) Q^T
    Mat3 metric = solver.eigenvectors()
                * metric_eigenvalues.asDiagonal()
                * solver.eigenvectors().transpose();

    // The reconstruction is symmetric analytically; average out round-off
    metric = Precision(0.5) * (metric + metric.transpose());

    return RightCauchyGreen(metric);
}

/**
 * @brief Deviatoric (isochoric) part of the Hencky strain.
 *
 *     dev(H) = H - tr(H) / 3 I
 *
 * With tr(H) = ln(J) the additive split
 *
 *     H = dev(H) + ln(J) / 3 I
 *
 * separates shape change and volume change exactly, not only to first order as
 * for infinitesimal strain. In particular det(exp(dev(H))) = exp(tr(dev(H))) = 1,
 * so the deviator alone describes a volume-preserving deformation.
 *
 * @return Trace-free logarithmic strain.
 */
HenckyStrain HenckyStrain::deviator() const {
    // Remove the spherical part tr(H) / 3 from every diagonal entry
    return HenckyStrain(Mat3(tensor() - (volumetric() / Precision(3)) * Mat3::Identity()));
}

/**
 * @brief Volumetric logarithmic strain.
 *
 * The trace is the sum of the principal logarithmic strains,
 *
 *     tr(H) = ln(lambda_1) + ln(lambda_2) + ln(lambda_3) = ln(lambda_1 lambda_2 lambda_3) = ln(J),
 *
 * i.e. the logarithm of the volume ratio.
 *
 * @return Volumetric logarithmic strain ln(J).
 */
Precision HenckyStrain::volumetric() const {
    return tensor().trace();
}

} // namespace fem
