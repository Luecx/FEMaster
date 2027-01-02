/**
 * @file cauchy_green.inl
 * @brief Implements storage and invariants shared by both Cauchy-Green tensors.
 *
 * @see cauchy_green.h
 * @see cauchy_green.cpp
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../tensor_components.h"

#include <Eigen/Cholesky>
#include <Eigen/LU>

#include <cmath>

namespace fem::continuum {

// Starts from the identity metric of the undeformed state.
template<int N, int Order>
CauchyGreen<N, Order>::CauchyGreen()
    : Base(detail::symmetric_to_voigt(Mat3::Identity(), Precision(2))) {}

/**
 * @brief Stores the supplied symmetric metric in engineering Voigt order.
 *
 * Symmetry and positive definiteness are caller preconditions: every metric
 * of the library is formed as F^T F or F F^T, which guarantees both for
 * admissible F.
 *
 * @param tensor Symmetric positive-definite metric, F^T F or F F^T.
 */
template<int N, int Order>
CauchyGreen<N, Order>::CauchyGreen(const Mat3& tensor)
    : Base(detail::symmetric_to_voigt(tensor, Precision(2))) {}

/**
 * @brief Reconstructs the full metric for tensor algebra in constitutive models.
 *
 * The stored shear components are 2 C_ij and are halved. The result is a copy;
 * writing to it does not change the stored metric.
 *
 * @return Symmetric metric tensor.
 */
template<int N, int Order>
Mat3 CauchyGreen<N, Order>::tensor() const {
    return detail::voigt_to_symmetric(this->value, Precision(0.5));
}

/** @brief Checks whether the symmetric metric is finite and positive definite. */
template<int N, int Order>
bool CauchyGreen<N, Order>::is_positive_definite() const {
    return this->value.allFinite() && Eigen::LLT<Mat3>(tensor()).info() == Eigen::Success;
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
template<int N, int Order>
Precision CauchyGreen<N, Order>::jacobian() const {
    // J = sqrt(det(C)) = sqrt(det(b))
    return std::sqrt(tensor().determinant());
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
template<int N, int Order>
Mat3 CauchyGreen<N, Order>::inverse() const {
    return tensor().inverse();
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
template<int N, int Order>
Vec3 CauchyGreen<N, Order>::invariants() const {
    const Mat3 C = tensor();

    // First invariant: sum of the squared principal stretches
    const Precision first  = C.trace();

    // Second invariant: sum of the pairwise products of the principal values,
    // written via the identity (sum c_i)^2 = sum c_i^2 + 2 sum_{i<j} c_i c_j
    const Precision second = Precision(0.5) * (first * first - (C * C).trace());

    // Third invariant: product of the principal values, i.e. J^2
    const Precision third  = C.determinant();

    return Vec3(first, second, third);
}

} // namespace fem::continuum
