#include "cauchy_green.h"
#include "../../core/logging.h"
#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>
#include <limits>
#include <algorithm>

namespace fem::detail {

bool metric_positive_definite(const Mat3& tensor) {
    return tensor.allFinite() && Eigen::LLT<Mat3>(tensor).info() == Eigen::Success;
}

Mat3 metric_stretch(const Mat3& tensor) {
    // Decompose the symmetric metric into principal values c_i (squared
    // principal stretches) and orthonormal principal directions Q
    Eigen::SelfAdjointEigenSolver<Mat3> solver(tensor);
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

    return stretch;
}

} // namespace fem::detail
