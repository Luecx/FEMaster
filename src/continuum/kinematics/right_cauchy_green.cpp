/**
 * @file right_cauchy_green.cpp
 * @brief Implements the right Cauchy-Green tensor and its strain conversions.
 *
 * Green-Lagrange strain is a linear function of C. Hencky strain requires the
 * matrix logarithm, which is evaluated spectrally because C is symmetric.
 *
 * @see right_cauchy_green.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#include "right_cauchy_green.h"

#include "../../core/logging.h"
#include "../strain/volume_strain_green_lagrange.h"
#include "../strain/volume_strain_hencky.h"

#include <Eigen/Eigenvalues>

#include <cmath>
#include <limits>

namespace fem {

// Preserve the material-metric type while using common Cauchy-Green storage
RightCauchyGreen::RightCauchyGreen(const Mat3& tensor)
    : CauchyGreen(tensor) {}

/**
 * @brief Converts the metric to Green-Lagrange strain.
 *
 *     E = 0.5 * (C - I)
 *
 * E vanishes in the undeformed state and linearizes about C = I to the
 * infinitesimal strain, which is why linear analyses need no separate measure.
 *
 * @return Total Green-Lagrange strain in the reference basis.
 */
VolumeStrainGreenLagrange RightCauchyGreen::green_lagrange() const {
    // Subtract the undeformed metric and halve the difference
    return VolumeStrainGreenLagrange(Mat3(Precision(0.5) * (tensor_ - Mat3::Identity())));
}

/**
 * @brief Converts the metric to Hencky (logarithmic) strain.
 *
 *     H = 0.5 * ln(C) = ln(U)
 *
 * with the right stretch tensor U = sqrt(C). Because C is symmetric positive
 * definite, the logarithm is evaluated spectrally:
 *
 *     C = Q diag(c_i) Q^T
 *     H = Q diag(0.5 * ln(c_i)) Q^T
 *
 * @return Total Hencky strain in the reference basis.
 */
VolumeStrainHencky RightCauchyGreen::hencky() const {
    // Decompose the symmetric metric into principal stretches squared and
    // principal directions
    Eigen::SelfAdjointEigenSolver<Mat3> solver(tensor_);
    logging::error(solver.info() == Eigen::Success,
        "RightCauchyGreen: eigendecomposition failed during Hencky strain evaluation");

    // The logarithm is only defined for strictly positive principal values
    const Vec3 eigenvalues = solver.eigenvalues();
    logging::error(eigenvalues.minCoeff() > std::numeric_limits<Precision>::min(),
        "RightCauchyGreen: metric is not positive definite, Hencky strain undefined");

    // Take half the logarithm of every principal value
    Vec3 log_eigenvalues;
    log_eigenvalues(0) = Precision(0.5) * std::log(eigenvalues(0));
    log_eigenvalues(1) = Precision(0.5) * std::log(eigenvalues(1));
    log_eigenvalues(2) = Precision(0.5) * std::log(eigenvalues(2));

    // Rotate the principal logarithmic strains back into the reference basis
    Mat3 hencky = solver.eigenvectors()
                * log_eigenvalues.asDiagonal()
                * solver.eigenvectors().transpose();

    // Remove round-off asymmetry introduced by the spectral reconstruction
    hencky = Precision(0.5) * (hencky + hencky.transpose());

    return VolumeStrainHencky(hencky);
}

} // namespace fem
