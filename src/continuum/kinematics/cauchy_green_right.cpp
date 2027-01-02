#include "cauchy_green_right.h"
#include "../../core/logging.h"
#include <Eigen/Eigenvalues>
#include <limits>

namespace fem::detail {

Mat3 metric_log_strain(const Mat3& tensor) {
    // Decompose the symmetric metric into squared principal stretches c_i and
    // principal directions (the columns of Q)
    Eigen::SelfAdjointEigenSolver<Mat3> solver(tensor);
    logging::error(solver.info() == Eigen::Success,
        "RightCauchyGreen: eigendecomposition failed during Hencky strain evaluation");

    // The logarithm is only defined for strictly positive principal values
    const Vec3 eigenvalues = solver.eigenvalues();
    logging::error(eigenvalues.minCoeff() > std::numeric_limits<Precision>::min(),
        "RightCauchyGreen: metric is not positive definite, Hencky strain undefined");

    // Principal logarithmic strains: 0.5 * ln(c_i) = ln(lambda_i)
    Vec3 log_eigenvalues;
    log_eigenvalues(0) = Precision(0.5) * std::log(eigenvalues(0));
    log_eigenvalues(1) = Precision(0.5) * std::log(eigenvalues(1));
    log_eigenvalues(2) = Precision(0.5) * std::log(eigenvalues(2));

    // Rotate the principal logarithmic strains back into the reference basis:
    // H = Q diag(ln(lambda_i)) Q^T
    Mat3 hencky = solver.eigenvectors()
                * log_eigenvalues.asDiagonal()
                * solver.eigenvectors().transpose();

    // The reconstruction is symmetric analytically; average out round-off
    hencky = Precision(0.5) * (hencky + hencky.transpose());

    return hencky;
}

} // namespace fem::detail
