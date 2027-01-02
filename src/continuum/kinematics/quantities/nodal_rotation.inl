/**
 * @file nodal_rotation.inl
 * @brief Implements the rotation tensor and rotated reference vectors.
 *
 * @see nodal_rotation.h
 * @see so3.h
 *
 * @author Finn Eggers
 * @date 02.01.2027
 */

#pragma once

#include "../../../math/so3.h"

namespace fem::continuum {

/**
 * @brief Evaluates the exponential map and the requested derivatives.
 *
 * The SO(3) routines return dR/dtheta_a and d2R/(dtheta_a dtheta_b) as
 * three-by-three matrices. They are sorted into one gradient column per
 * rotation component and one Hessian per entry of vec(R).
 *
 * @param theta Total axis-angle vector.
 */
template<int Order>
NodalRotation<Order>::NodalRotation(const Vec3& theta) {
    // Rotation tensor, evaluated together with the requested derivatives
    Mat3 R;
    if constexpr (Order == 0) {
        R = math::so3::rotation_matrix(theta);
    } else {
        std::array<Mat3, 3> first;

        if constexpr (Base::has_hessian) {
            // Evaluate all derivatives together and sort the second ones
            std::array<std::array<Mat3, 3>, 3> second;
            math::so3::rotation_matrix_second_derivatives(theta, R, first, second);

            for (Index a = 0; a < 3; ++a) {
                for (Index b = 0; b < 3; ++b) {
                    for (Index i = 0; i < 9; ++i) this->hessian[i](a, b) = second[a][b].data()[i];
                }
            }
        } else {
            math::so3::rotation_matrix_first_derivatives(theta, R, first);
        }

        // Column a of the gradient is vec(dR / dtheta_a)
        for (Index a = 0; a < 3; ++a)
            this->gradient.col(a) = Eigen::Map<const StaticVector<9>>(first[a].data());
    }

    // Store vec(R) in the same order as the derivative rows
    this->value = Eigen::Map<const StaticVector<9>>(R.data());
}

/**
 * @brief Reconstructs the rotation tensor.
 *
 * The nine components are stored column by column, R_ij = value(3j + i).
 *
 * @return Rotation tensor R(theta).
 */
template<int Order>
Mat3 NodalRotation<Order>::tensor() const {
    return Eigen::Map<const Mat3>(this->value.data());
}

/**
 * @brief Rotates a fixed reference vector.
 *
 * For a constant vector D the result is linear in R,
 *
 *     d_i = R_ik D_k,
 *
 * so gradient and Hessians of d are the same combination of those of R. The
 * entry R_ik is component 3k + i of vec(R).
 *
 * @param reference Constant reference vector D, for example a shell director.
 * @return Rotated vector with derivatives in the rotation components.
 */
template<int Order>
Quantity<3, 3, Order> NodalRotation<Order>::rotate(const Vec3& reference) const {
    Quantity<3, 3, Order> out(Vec3(tensor() * reference));

    // Combine the gradient blocks of the three columns of R
    if constexpr (Base::has_jacobian) {
        for (Index k = 0; k < 3; ++k)
            out.gradient.noalias() += reference(k) * this->gradient.template block<3, 3>(3 * k, 0);
    }

    // Combine the Hessians of R_ik over the column index k
    if constexpr (Base::has_hessian) {
        for (Index k = 0; k < 3; ++k) {
            for (Index i = 0; i < 3; ++i) out.hessian[i].noalias() += reference(k) * this->hessian[3 * k + i];
        }
    }
    return out;
}

} // namespace fem::continuum
