/**
 * @file cauchy_green.cpp
 * @brief Implements the spectral square root shared by both Cauchy-Green tensors.
 *
 * The eigendecomposition is kept out of the headers. It has no derivatives with
 * respect to inputs and is therefore instantiated for the value-only form.
 *
 * @see cauchy_green.h
 * @see cauchy_green.inl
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

namespace fem::continuum {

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
template<int N, int Order>
DeformationGradient<N, Order> CauchyGreen<N, Order>::stretch() const requires(N == 0 && Order == 0) {
    // Decompose the symmetric metric into principal values c_i (squared
    // principal stretches) and orthonormal principal directions Q
    Eigen::SelfAdjointEigenSolver<Mat3> solver(this->tensor());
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

    return DeformationGradient<N, Order>(stretch);
}

// Only the value-only form exists, so it is instantiated once here
template DeformationGradient<> CauchyGreen<>::stretch() const;

} // namespace fem::continuum
