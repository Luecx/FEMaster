/**
 * @file volume_strain_hencky.cpp
 * @brief Implements construction and conversion of Hencky strain.
 *
 * The implementation reuses the engineering-shear storage of `VolumeStrain`
 * while preserving the Hencky type across basis transformations, and provides
 * the inverse map back to the right Cauchy-Green metric through the spectral
 * matrix exponential.
 *
 * @see volume_strain_hencky.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#include "volume_strain_hencky.h"

#include "../../core/logging.h"
#include "../kinematics/right_cauchy_green.h"

#include <Eigen/Eigenvalues>

#include <cmath>

namespace fem {

// Preserve the Hencky type for either supported representation
VolumeStrainHencky::VolumeStrainHencky(const Vec6& voigt)
    : VolumeStrain(voigt) {}

VolumeStrainHencky::VolumeStrainHencky(const Mat3& tensor)
    : VolumeStrain(tensor) {}

// Rotate reference strain without losing its Hencky type
VolumeStrainHencky VolumeStrainHencky::transformed(const cos::Basis& from_basis,
                                                   const cos::Basis& to_basis) const {
    return VolumeStrainHencky(VolumeStrain::transformed(from_basis, to_basis).tensor());
}

/**
 * @brief Recovers the right Cauchy-Green metric from Hencky strain.
 *
 *     C = exp(2 H)
 *
 * This is the exact inverse of `RightCauchyGreen::hencky()`. H is symmetric, so
 * the exponential is evaluated spectrally:
 *
 *     H = Q diag(h_i) Q^T
 *     C = Q diag(exp(2 h_i)) Q^T
 *
 * Every finite H maps to a symmetric positive-definite C.
 *
 * @return Material metric C in the same reference basis as the strain.
 */
RightCauchyGreen VolumeStrainHencky::right_cauchy_green() const {
    // Decompose the symmetric logarithmic strain into principal values and
    // principal directions
    Eigen::SelfAdjointEigenSolver<Mat3> solver(tensor());
    logging::error(solver.info() == Eigen::Success,
        "VolumeStrainHencky: eigendecomposition failed during metric reconstruction");

    // Exponentiate twice every principal logarithmic strain
    const Vec3 eigenvalues = solver.eigenvalues();

    Vec3 metric_eigenvalues;
    metric_eigenvalues(0) = std::exp(Precision(2) * eigenvalues(0));
    metric_eigenvalues(1) = std::exp(Precision(2) * eigenvalues(1));
    metric_eigenvalues(2) = std::exp(Precision(2) * eigenvalues(2));

    // Rotate the principal metric values back into the reference basis
    Mat3 metric = solver.eigenvectors()
                * metric_eigenvalues.asDiagonal()
                * solver.eigenvectors().transpose();

    // Remove round-off asymmetry introduced by the spectral reconstruction
    metric = Precision(0.5) * (metric + metric.transpose());

    return RightCauchyGreen(metric);
}

/**
 * @brief Returns the deviatoric (isochoric) part of the Hencky strain.
 *
 *     dev(H) = H - tr(H) / 3 I
 *
 * Because tr(H) = ln(J), the split H = dev(H) + ln(J) / 3 I separates the
 * isochoric and volumetric deformation exactly, not only to first order.
 *
 * @return Trace-free logarithmic strain.
 */
VolumeStrainHencky VolumeStrainHencky::deviator() const {
    // Remove the spherical part from the diagonal
    return VolumeStrainHencky(Mat3(tensor() - (volumetric() / Precision(3)) * Mat3::Identity()));
}

/**
 * @brief Returns the volumetric logarithmic strain.
 *
 *     tr(H) = 0.5 * ln(det C) = ln(J)
 *
 * @return Logarithm of the volume ratio.
 */
Precision VolumeStrainHencky::volumetric() const {
    return tensor().trace();
}

} // namespace fem
