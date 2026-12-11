/**
 * @file cauchy_green_right.cpp
 * @brief Implements the right Cauchy-Green tensor and its strain conversions.
 *
 * Green-Lagrange strain is a linear function of C. Hencky strain requires the
 * matrix logarithm, which is evaluated spectrally because C is symmetric.
 *
 * @see cauchy_green_right.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "cauchy_green_right.h"

#include "../../core/logging.h"
#include "../strain/strain_green_lagrange.h"
#include "../strain/strain_hencky.h"

#include <Eigen/Eigenvalues>

#include <cmath>
#include <limits>

namespace fem {

// Preserves the material-metric type while using the common Cauchy-Green storage.
RightCauchyGreen::RightCauchyGreen(const Mat3& tensor)
    : CauchyGreen(tensor) {}

/**
 * @brief Green-Lagrange strain E = 0.5 * (C - I).
 *
 * The change of the squared length of a reference line element is
 *
 *     |dx|^2 - |dX|^2 = dX . (C - I) dX = 2 dX . E dX,
 *
 * so E measures exactly that change and vanishes in the undeformed state
 * C = I. With F = I + grad(u),
 *
 *     E = 0.5 * (grad(u) + grad(u)^T + grad(u)^T grad(u)),
 *
 * whose linear part is the infinitesimal strain. This is why linear analyses
 * need no separate small-strain measure: they use the tangent of E about u = 0.
 *
 * @return Total Green-Lagrange strain in the reference basis.
 */
GreenLagrangeStrain RightCauchyGreen::green_lagrange() const {
    // Subtract the undeformed metric and halve the difference
    return GreenLagrangeStrain(Mat3(Precision(0.5) * (tensor_ - Mat3::Identity())));
}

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
HenckyStrain RightCauchyGreen::hencky() const {
    // Decompose the symmetric metric into squared principal stretches c_i and
    // principal directions (the columns of Q)
    Eigen::SelfAdjointEigenSolver<Mat3> solver(tensor_);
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

    return HenckyStrain(hencky);
}

} // namespace fem
