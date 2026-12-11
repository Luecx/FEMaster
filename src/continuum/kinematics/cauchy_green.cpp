/**
 * @file cauchy_green.cpp
 * @brief Implements storage and invariants shared by both Cauchy-Green tensors.
 *
 * @see cauchy_green.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "cauchy_green.h"

#include "deformation_gradient.h"
#include "../../core/logging.h"

#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>
#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <limits>

namespace fem {

/**
 * @brief Stores the supplied metric as given.
 *
 * Symmetry and positive definiteness are caller preconditions: every metric
 * of the library is formed as F^T F or F F^T, which guarantees both for
 * admissible F.
 *
 * @param tensor Symmetric positive-definite metric, F^T F or F F^T.
 */
CauchyGreen::CauchyGreen(const Mat3& tensor)
    : tensor_(tensor) {}

// Exposes the full metric for tensor algebra in constitutive models.
const Mat3& CauchyGreen::tensor() const {
    return tensor_;
}

Mat3& CauchyGreen::tensor() {
    return tensor_;
}

/** @brief Checks whether the symmetric metric is finite and positive definite. */
bool CauchyGreen::is_positive_definite() const {
    return tensor_.allFinite() && Eigen::LLT<Mat3>(tensor_).info() == Eigen::Success;
}

/**
 * @brief Volume ratio J recovered from the metric.
 *
 * Both metrics are products of F with its transpose, so by the product rule of
 * determinants
 *
 *     det(C) = det(F^T) det(F) = det(F)^2 = J^2,
 *
 * and identically det(b) = J^2. For admissible deformations J > 0, hence the
 * positive root returns J without access to F itself.
 *
 * @return Volume ratio J of the deformation that produced the metric.
 */
Precision CauchyGreen::jacobian() const {
    // J = sqrt(det(C)) = sqrt(det(b))
    return std::sqrt(tensor_.determinant());
}

/**
 * @brief Inverse metric C^-1 (or b^-1).
 *
 * C^-1 = F^-1 F^-T appears in every pull-back of spatial quantities and in the
 * derivative of J with respect to C, dJ/dC = 0.5 J C^-1. Positive definiteness
 * of the metric guarantees a regular matrix.
 *
 * @return Inverse metric.
 */
Mat3 CauchyGreen::inverse() const {
    return tensor_.inverse();
}

/**
 * @brief Principal invariants of the metric.
 *
 * The characteristic polynomial of C with principal values c_i = lambda_i^2 is
 *
 *     det(C - c I) = -c^3 + I1 c^2 - I2 c + I3,
 *
 * with coefficients
 *
 *     I1 = c1 + c2 + c3                = tr(C),
 *     I2 = c1 c2 + c2 c3 + c3 c1       = 0.5 * (tr(C)^2 - tr(C^2)),
 *     I3 = c1 c2 c3                    = det(C) = J^2.
 *
 * C and b share their principal values, so the invariants are identical for
 * both metrics and isotropic hyperelastic models can be written in either.
 *
 * @return Principal invariants ordered as [I1, I2, I3].
 */
Vec3 CauchyGreen::invariants() const {
    // First invariant: sum of the squared principal stretches
    const Precision first  = tensor_.trace();

    // Second invariant: sum of the pairwise products of the principal values,
    // written via the identity (sum c_i)^2 = sum c_i^2 + 2 sum_{i<j} c_i c_j
    const Precision second = Precision(0.5) * (first * first - (tensor_ * tensor_).trace());

    // Third invariant: product of the principal values, i.e. J^2
    const Precision third  = tensor_.determinant();

    return Vec3(first, second, third);
}

/**
 * @brief Symmetric positive-definite square root of the metric.
 *
 * The polar decomposition splits F into a rotation R and a symmetric stretch,
 *
 *     F = R U = V R,
 *
 * so that C = F^T F = U R^T R U = U^2 and b = F F^T = V R R^T V = V^2. The
 * square root of C is therefore the right stretch tensor U, the square root of
 * b the left stretch tensor V. Both map line elements like a deformation
 * gradient and are returned as one.
 *
 * The root is evaluated spectrally. With C = Q diag(c_i) Q^T and c_i > 0,
 *
 *     U = Q diag(sqrt(c_i)) Q^T
 *
 * squares back to Q diag(c_i) Q^T = C because Q^T Q = I.
 *
 * @return Stretch tensor U for C, or V for b.
 */
DeformationGradient CauchyGreen::stretch() const {
    // Decompose the symmetric metric into principal values c_i (squared
    // principal stretches) and orthonormal principal directions Q
    Eigen::SelfAdjointEigenSolver<Mat3> solver(tensor_);
    logging::error(solver.info() == Eigen::Success,
        "CauchyGreen: eigendecomposition failed during stretch evaluation");

    // Every principal value must be clearly positive relative to the largest
    // one; a nearly singular metric would lose accuracy in the square root
    const Vec3      eigenvalues = solver.eigenvalues();
    const Precision scale       = std::max(Precision(1), eigenvalues.cwiseAbs().maxCoeff());
    logging::error(eigenvalues.minCoeff()
                   > Precision(100) * std::numeric_limits<Precision>::epsilon() * scale,
        "CauchyGreen: metric is not positive definite");

    // Principal stretches lambda_i = sqrt(c_i), rotated back into the basis of
    // the metric: U = Q diag(lambda_i) Q^T
    Mat3 stretch = solver.eigenvectors()
                 * eigenvalues.cwiseSqrt().asDiagonal()
                 * solver.eigenvectors().transpose();

    // The reconstruction is symmetric analytically; average out round-off
    stretch = Precision(0.5) * (stretch + stretch.transpose());

    return DeformationGradient(stretch);
}

} // namespace fem
