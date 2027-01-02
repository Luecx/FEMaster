/**
 * @file norm.inl
 * @brief Implements the Euclidean norm and its first two derivatives.
 *
 * @see norm.h
 *
 * @author Finn Eggers
 * @date 02.01.2027
 */

#pragma once

#include "detail/compose.h"

#include <stdexcept>

namespace fem::continuum {

/**
 * @brief Evaluates the norm with the vector components as inputs.
 *
 * @param x Vector whose length is evaluated.
 */
template<int N, int Order>
Norm<N, Order>::Norm(const Vec3& x) requires(N == 3)
    : Norm(independent(x)) {}

/**
 * @brief Evaluates the norm of a three-component quantity.
 *
 * With the unit direction n = x / r the derivatives with respect to x are
 *
 *     dr / dx   = n^T,
 *     d2r / dx2 = (I - n n^T) / r.
 *
 * The chain rule with x(q) gives the derivatives with respect to the inputs.
 *
 * @tparam Input Quantity type with three components and matching inputs and order.
 * @param x Vector x(q) with its derivatives.
 */
template<int N, int Order>
template<class Input>
Norm<N, Order>::Norm(const Input& x) {
    static_assert(Input::components == 3 && Input::inputs == N && Input::order == Order);

    // Value of the outer map r(x)
    Quantity<1, 3, Order> local;
    const Precision r = x.value.norm();
    local.value(0) = r;

    // Unit direction; undefined for a vanishing vector
    if constexpr (Base::has_jacobian) {
        if (!(r > Precision(0))) throw std::domain_error("Norm derivative at zero");
        local.gradient = x.value.transpose() / r;
    }

    // Projector onto the plane normal to x, scaled by 1 / r
    if constexpr (Base::has_hessian) {
        const Vec3 direction = x.value / r;
        local.hessian[0] = (Mat3::Identity() - direction * direction.transpose()) / r;
    }

    // Chain with dx/dq and d2x/dq2
    detail::compose(local, x, *this);
}

/**
 * @brief Interprets a vector as the identity map of its own components.
 *
 * @param x Vector components.
 * @return Quantity with unit gradient and zero Hessians.
 */
template<int N, int Order>
Quantity<3, 3, Order> Norm<N, Order>::independent(const Vec3& x) {
    Quantity<3, 3, Order> out(x);
    if constexpr (Base::has_jacobian) out.gradient.setIdentity();
    return out;
}

} // namespace fem::continuum
