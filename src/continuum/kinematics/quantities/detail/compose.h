/**
 * @file compose.h
 * @brief Chains the derivatives of nested and linearly mapped quantities.
 *
 * @see quantity.h
 *
 * @author Finn Eggers
 * @date 02.01.2027
 */

#pragma once

#include "../../../quantity.h"

namespace fem::continuum::detail {

/**
 * @brief Chain rule for y(x(q)) up to second order.
 *
 * The outer map has already been evaluated at the inner value. With the outer
 * derivatives J = dy/dx and H^i = d2y_i/dx2 follows
 *
 *     dy_i / dq   = J_ij dx_j / dq,
 *     d2y_i / dq2 = (dx/dq)^T H^i (dx/dq) + sum_j J_ij d2x_j / dq2.
 *
 * The inner value may be stored in another shape than its derivative rows.
 *
 * @param outer Outer map y(x) with derivatives with respect to x.
 * @param inner Inner map x(q) with derivatives with respect to q.
 * @param out Composed map y(q).
 */
template<class Outer, class Inner, class Result>
void compose(const Outer& outer, const Inner& inner, Result& out) {
    static_assert(Outer::inputs == Inner::components);
    static_assert(Outer::components == Result::components);
    static_assert(Inner::inputs == Result::inputs);
    static_assert(Outer::order == Inner::order && Inner::order == Result::order);

    // The value is already known from the outer evaluation
    out.value = outer.value;

    // First derivative: product of both gradients
    if constexpr (Result::has_jacobian) out.gradient.noalias() = outer.gradient * inner.gradient;

    // Second derivative: curvature of the outer map plus curvature of the inner map
    if constexpr (Result::has_hessian) {
        for (Index i = 0; i < Result::components; ++i) {
            out.hessian[i].noalias() = inner.gradient.transpose() * outer.hessian[i] * inner.gradient;
            for (Index j = 0; j < Inner::components; ++j)
                out.hessian[i].noalias() += outer.gradient(i, j) * inner.hessian[j];
        }
    }
}

/**
 * @brief Derivatives of a constant linear map y = A x(q).
 *
 * Basis changes, component scales and tying interpolations do not depend on the
 * inputs, so gradient rows and Hessians are combined with A alone. The caller
 * sets the mapped value, which may use another storage shape.
 *
 * @param out Mapped quantity whose value has already been set.
 * @param in Quantity x(q).
 * @param A Constant map between the derivative coordinates.
 */
template<class Result, class Input, class Derived>
void linear_derivatives(Result& out, const Input& in, const Eigen::MatrixBase<Derived>& A) {
    static_assert(Result::inputs == Input::inputs && Result::order == Input::order);

    // First derivative rows
    if constexpr (Result::has_jacobian) out.gradient.noalias() = A * in.gradient;

    // Component Hessians, skipping structural zeros of the map
    if constexpr (Result::has_hessian) {
        for (Index i = 0; i < Result::components; ++i) {
            out.hessian[i].setZero();
            for (Index j = 0; j < Input::components; ++j) {
                if (A(i, j) != Precision(0)) out.hessian[i].noalias() += A(i, j) * in.hessian[j];
            }
        }
    }
}

} // namespace fem::continuum::detail
