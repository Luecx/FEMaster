/**
 * @file strain_hencky.cpp
 * @brief Implements the spectral matrix exponential of Hencky strain.
 *
 * The eigendecomposition is kept out of the headers. It has no derivatives with
 * respect to inputs and is therefore instantiated for the value-only form.
 *
 * @see strain_hencky.h
 * @see strain_hencky.inl
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "strain_hencky.h"

#include "../../core/logging.h"
#include "../kinematics/cauchy_green_right.h"

#include <Eigen/Eigenvalues>

#include <cmath>

namespace fem::continuum {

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
template<int N, int Order>
RightCauchyGreen<N, Order> HenckyStrain<N, Order>::right_cauchy_green() const requires(N == 0 && Order == 0) {
    // Decompose the symmetric logarithmic strain into principal values h_i and
    // orthonormal principal directions Q
    Eigen::SelfAdjointEigenSolver<Mat3> solver(this->tensor());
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

    return RightCauchyGreen<N, Order>(metric);
}

// Only the value-only form exists, so it is instantiated once here
template RightCauchyGreen<> HenckyStrain<>::right_cauchy_green() const;

} // namespace fem::continuum
