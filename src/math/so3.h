/**
 * @file so3.h
 * @brief Utility functions for finite 3D rotations.
 *
 * Provides the exponential map from a rotation vector to its rotation matrix,
 * the inverse logarithm and the right Jacobian that maps rotation-vector rates
 * to body-fixed rotation rates. The exponential map and the right Jacobian are
 * available with first and second derivatives with respect to the
 * rotation-vector components.
 */

#pragma once

#include "../core/types_eig.h"

#include <array>

namespace fem::math::so3 {

Mat3 rotation_matrix(const Vec3& rotation_vector);

void rotation_matrix_first_derivatives(
    const Vec3&          rotation_vector,
    Mat3&                rotation_matrix,
    std::array<Mat3, 3>& first_derivatives
);

void rotation_matrix_second_derivatives(
    const Vec3&                         rotation_vector,
    Mat3&                               rotation_matrix,
    std::array<Mat3, 3>&                first_derivatives,
    std::array<std::array<Mat3, 3>, 3>& second_derivatives
);

// Shortest rotation vector of a rotation matrix, unique below 180 degrees
Vec3 rotation_vector(const Mat3& rotation_matrix);

// Right Jacobian J_r with R^T dR = skew(J_r(phi) dphi) for R = Exp(phi)
Mat3 right_jacobian(const Vec3& rotation_vector);

void right_jacobian_first_derivatives(
    const Vec3&          rotation_vector,
    Mat3&                right_jacobian,
    std::array<Mat3, 3>& first_derivatives
);

void right_jacobian_second_derivatives(
    const Vec3&                         rotation_vector,
    Mat3&                               right_jacobian,
    std::array<Mat3, 3>&                first_derivatives,
    std::array<std::array<Mat3, 3>, 3>& second_derivatives
);

} // namespace fem::math::so3
