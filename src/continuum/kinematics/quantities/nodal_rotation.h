/**
 * @file nodal_rotation.h
 * @brief Declares the rotation tensor of a total axis-angle vector.
 *
 * @see nodal_rotation.inl
 * @see quantity.h
 *
 * @author Finn Eggers
 * @date 02.01.2027
 */

#pragma once

#include "../../quantity.h"

namespace fem::continuum {

/**
 * @brief Rotation R(theta) = exp(skew(theta)) with derivatives in theta.
 *
 * The inputs are the three components of the total axis-angle vector. The
 * value and derivative rows use the column-major components vec(R).
 *
 * @tparam Order Highest stored derivative: 0 value, 1 gradient, 2 Hessians.
 */
template<int Order = 0>
struct NodalRotation : Quantity<9, 3, Order> {
    using Base = Quantity<9, 3, Order>;

    // Evaluates the exponential map of a total axis-angle vector
    explicit NodalRotation(const Vec3& theta);

    // Reconstructs the rotation tensor from column-major components
    [[nodiscard]] Mat3 tensor() const;

    // Rotates a fixed reference vector, d = R(theta) D
    [[nodiscard]] Quantity<3, 3, Order> rotate(const Vec3& reference) const;
};

} // namespace fem::continuum

#include "nodal_rotation.inl"
