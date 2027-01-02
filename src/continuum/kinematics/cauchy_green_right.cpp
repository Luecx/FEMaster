/**
 * @file cauchy_green_right.cpp
 * @brief Implements the spectral matrix logarithm of the right Cauchy-Green tensor.
 *
 * Hencky strain requires the matrix logarithm, which is evaluated spectrally
 * because C is symmetric. The eigendecomposition is kept out of the headers. It
 * has no derivatives with respect to inputs and is therefore instantiated for
 * the value-only form.
 *
 * @see cauchy_green_right.h
 * @see cauchy_green_right.inl
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "cauchy_green_right.h"

#include "../../core/logging.h"
#include "../strain/strain_hencky.h"

#include <Eigen/Eigenvalues>

#include <cmath>
#include <limits>

namespace fem::continuum {

/**
 * @brief Hencky (logarithmic) strain H = 0.5 * ln(C) = ln(U).
 *
 * The logarithm of the principal stretches, ln(lambda_i), is the strain
 * measure that adds up exactly for successive coaxial stretches and whose
 * trace equals the logarithmic volume change,
 *
 *     tr(H) = sum ln(lambda_i) = ln(lambda_1 lambda_2 lambda_3) = ln(J).
 *
 * C is symmetric positive definite, so the matrix logarithm is evaluated
 * spectrally with c_i = lambda_i^2:
 *
 *     C = Q diag(c_i) Q^T    =>    H = Q diag(0.5 * ln(c_i)) Q^T.
 *
 * @return Total Hencky strain in the reference basis.
 */
template<int N, int Order>
HenckyStrain<N, Order> RightCauchyGreen<N, Order>::hencky() const requires(N == 0 && Order == 0) {
    // Decompose the symmetric metric into squared principal stretches c_i and
    // principal directions (the columns of Q)
    Eigen::SelfAdjointEigenSolver<Mat3> solver(this->tensor());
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

    return HenckyStrain<N, Order>(hencky);
}

// Only the value-only form exists, so it is instantiated once here
template HenckyStrain<> RightCauchyGreen<>::hencky() const;

} // namespace fem::continuum
