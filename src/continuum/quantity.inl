/**
 * @file quantity.inl
 * @brief Implements the linear operations on values and derivatives.
 *
 * @see quantity.h
 *
 * @author Finn Eggers
 * @date 02.01.2027
 */

#pragma once

#include <utility>

namespace fem::continuum {

/**
 * @brief Constructs a constant map.
 *
 * A given value does not depend on the inputs, hence all derivatives are zero.
 *
 * @param value Value in its storage shape.
 */
template<int M, int N, int Order, class Storage>
Quantity<M, N, Order, Storage>::Quantity(Storage value)
    : value(std::move(value)) {
    zero_derivatives();
}

/** @brief Sets every stored derivative to zero and keeps the value. */
template<int M, int N, int Order, class Storage>
void Quantity<M, N, Order, Storage>::zero_derivatives() {
    if constexpr (has_jacobian) gradient.setZero();
    if constexpr (has_hessian) {
        for (auto& component : hessian) component.setZero();
    }
}

/** @brief Sets value and derivatives to zero, the start of an accumulation. */
template<int M, int N, int Order, class Storage>
void Quantity<M, N, Order, Storage>::set_zero() requires(std::is_same_v<Storage, StaticVector<M>>) {
    value.setZero();
    zero_derivatives();
}

/**
 * @brief Adds a constant linear map of another quantity.
 *
 * For y = y + A x with A independent of the inputs the derivatives follow the
 * same linear combination,
 *
 *     y_i += A_ij x_j,    dy_i += A_ij dx_j,    d2y_i += A_ij d2x_j.
 *
 * @tparam K Number of components of the other quantity.
 * @tparam Derived Eigen expression of the map.
 * @param A Constant M x K map.
 * @param other Quantity with the same inputs and order.
 */
template<int M, int N, int Order, class Storage>
template<int K, class Derived>
void Quantity<M, N, Order, Storage>::add_transformed(
    const Eigen::MatrixBase<Derived>& A,
    const Quantity<K, N, Order>&      other
) requires(std::is_same_v<Storage, StaticVector<M>>) {
    // Map value and gradient rows
    value.noalias() += A * other.value;
    if constexpr (has_jacobian) gradient.noalias() += A * other.gradient;

    // Combine the component Hessians and skip structural zeros of the map
    if constexpr (has_hessian) {
        for (Index i = 0; i < M; ++i) {
            for (Index j = 0; j < K; ++j) {
                if (A(i, j) != Precision(0)) hessian[i].noalias() += A(i, j) * other.hessian[j];
            }
        }
    }
}

/**
 * @brief Adds the contraction of all component Hessians with given weights.
 *
 *     K_jk += sum_i w_i d2y_i / (dq_j dq_k)
 *
 * With strain components and work-conjugate stresses as weights this is the
 * geometric stiffness of one integration point.
 *
 * @tparam Derived Eigen expression of the weights.
 * @param target N x N matrix that receives the contribution.
 * @param weights One weight per component.
 */
template<int M, int N, int Order, class Storage>
template<class Derived>
void Quantity<M, N, Order, Storage>::add_weighted_hessian(
    StaticMatrix<N, N>&               target,
    const Eigen::MatrixBase<Derived>& weights
) const requires(has_hessian) {
    for (Index i = 0; i < M; ++i) target.noalias() += weights(i) * hessian[i];
}

} // namespace fem::continuum
