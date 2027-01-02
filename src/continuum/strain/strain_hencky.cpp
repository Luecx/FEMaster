#include "strain_hencky.h"
#include "../../core/logging.h"
#include <Eigen/Eigenvalues>

namespace fem::detail {

Mat3 hencky_metric(const Mat3& tensor) {
    // Decompose the symmetric logarithmic strain into principal values h_i and
    // orthonormal principal directions Q
    Eigen::SelfAdjointEigenSolver<Mat3> solver(tensor);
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

    return metric;
}

} // namespace fem::detail
