/**
 * @file cauchy_green.cpp
 * @brief Implements storage and invariants shared by both Cauchy-Green tensors.
 *
 * @see cauchy_green.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#include "cauchy_green.h"

#include "deformation_gradient.h"
#include "../../core/logging.h"

#include <Eigen/Eigenvalues>
#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <limits>

namespace fem {

// Store the supplied metric as given; symmetry is a caller precondition
CauchyGreen::CauchyGreen(const Mat3& tensor)
    : tensor_(tensor) {}

// Expose the full metric for tensor algebra in constitutive models
const Mat3& CauchyGreen::tensor() const {
    return tensor_;
}

Mat3& CauchyGreen::tensor() {
    return tensor_;
}

/**
 * @brief Returns the volume ratio J = sqrt(det).
 *
 * Because det(C) = det(b) = det(F)^2, the square root recovers J = det(F) for
 * admissible deformations without access to F itself.
 *
 * @return Volume ratio of the deformation that produced the metric.
 */
Precision CauchyGreen::jacobian() const {
    return std::sqrt(tensor_.determinant());
}

// Invert the metric; positive definiteness guarantees a regular matrix
Mat3 CauchyGreen::inverse() const {
    return tensor_.inverse();
}

/**
 * @brief Returns the three principal invariants of the metric.
 *
 *     I1 = tr(C)
 *     I2 = 0.5 * (tr(C)^2 - tr(C^2))
 *     I3 = det(C)
 *
 * The invariants are identical for C and b, which is why they live in the base.
 *
 * @return Invariants ordered as [I1, I2, I3].
 */
Vec3 CauchyGreen::invariants() const {
    // First invariant: trace of the metric
    const Precision first  = tensor_.trace();

    // Second invariant from the trace of the squared metric
    const Precision second = Precision(0.5) * (first * first - (tensor_ * tensor_).trace());

    // Third invariant: determinant, equal to J^2
    const Precision third  = tensor_.determinant();

    return Vec3(first, second, third);
}

/**
 * @brief Returns the symmetric positive-definite square root of the metric.
 *
 *     C = U^2,    b = V^2
 *
 * U and V are the right and left stretch tensors of the polar decomposition
 * F = R U = V R. Both are deformation gradients themselves, which is why the
 * result is returned as `DeformationGradient`. The root is evaluated
 * spectrally:
 *
 *     C = Q diag(c_i) Q^T    =>    U = Q diag(sqrt(c_i)) Q^T
 *
 * Positive definiteness is checked relative to the largest principal value, so
 * nearly singular metrics are rejected before the root loses accuracy.
 *
 * @return Stretch tensor U for C, or V for b.
 */
DeformationGradient CauchyGreen::stretch() const {
    // Decompose the symmetric metric into principal values and directions
    Eigen::SelfAdjointEigenSolver<Mat3> solver(tensor_);
    logging::error(solver.info() == Eigen::Success,
        "CauchyGreen: eigendecomposition failed during stretch evaluation");

    // Every principal value must be clearly positive relative to the metric scale
    const Vec3      eigenvalues = solver.eigenvalues();
    const Precision scale       = std::max(Precision(1), eigenvalues.cwiseAbs().maxCoeff());
    logging::error(eigenvalues.minCoeff()
                   > Precision(100) * std::numeric_limits<Precision>::epsilon() * scale,
        "CauchyGreen: metric is not positive definite");

    // Rotate the principal stretches back into the basis of the metric
    Mat3 stretch = solver.eigenvectors()
                 * eigenvalues.cwiseSqrt().asDiagonal()
                 * solver.eigenvectors().transpose();

    // Remove round-off asymmetry introduced by the spectral reconstruction
    stretch = Precision(0.5) * (stretch + stretch.transpose());

    return DeformationGradient(stretch);
}

} // namespace fem
