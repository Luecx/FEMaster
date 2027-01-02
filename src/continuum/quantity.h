/**
 * @file quantity.h
 * @brief Declares the common storage of a continuum measure and its derivatives.
 *
 * A `Quantity` is an evaluated map q -> y(q) from N independent inputs to M
 * scalar components. Depending on Order it stores
 *
 *     Order = 0:  y
 *     Order = 1:  y and the gradient G_ij = dy_i / dq_j
 *     Order = 2:  y, G and the Hessians H^i_jk = d2y_i / (dq_j dq_k).
 *
 * The value may be stored in another shape than its derivative rows. Tensor
 * measures keep a three-by-three matrix, while their derivative rows follow the
 * component order documented by the concrete measure.
 *
 * @see quantity.inl
 * @see quantity_fwd.h
 *
 * @author Finn Eggers
 * @date 02.01.2027
 */

#pragma once

#include "../core/types_eig.h"
#include "../core/types_num.h"

#include <array>
#include <type_traits>

namespace fem::continuum {

/**
 * @brief Value, gradient and Hessians of a map from N inputs to M components.
 *
 * Derivatives that are not requested are replaced by an empty type, so access
 * to them fails at compile time. All members are public; the caller keeps value
 * and derivatives consistent when writing them directly.
 *
 * @tparam M Number of scalar components.
 * @tparam N Number of independent inputs, zero for a pure value.
 * @tparam Order Highest stored derivative: 0 value, 1 gradient, 2 Hessians.
 * @tparam Storage Eigen type of the value, for example Mat3 for tensor measures.
 */
template<int M, int N = 0, int Order = 0, class Storage = StaticVector<M>>
struct Quantity {
    static_assert(M > 0 && N >= 0);
    static_assert(Order >= 0 && Order <= 2);
    static_assert(Order == 0 || N > 0);

    // Dimensions of the map
    static constexpr int components = M;
    static constexpr int inputs     = N;
    static constexpr int order      = Order;

    // Derivatives available for this order
    static constexpr bool has_jacobian = Order >= 1;
    static constexpr bool has_hessian  = Order >= 2;

    // Placeholder of a derivative that is not stored
    struct Empty {};

    // Value in its natural shape
    Storage value;

    // Gradient dy_i / dq_j with one row per component
    std::conditional_t<has_jacobian, StaticMatrix<M, N>, Empty> gradient;

    // Symmetric Hessian d2y_i / (dq_j dq_k) of every component
    std::conditional_t<has_hessian, std::array<StaticMatrix<N, N>, M>, Empty> hessian;

    // Leaves value and derivatives uninitialized
    Quantity() = default;

    // Constructs a constant map with zero derivatives
    explicit Quantity(Storage value);

    // Resets the stored derivatives, or value and derivatives
    void zero_derivatives();
    void set_zero() requires(std::is_same_v<Storage, StaticVector<M>>);

    // Adds the constant linear map A of another quantity with equal inputs
    template<int K, class Derived>
    void add_transformed(const Eigen::MatrixBase<Derived>& A,
                         const Quantity<K, N, Order>&      other) requires(std::is_same_v<Storage, StaticVector<M>>);

    // Adds sum_i w_i H^i, the contraction of all Hessians with M weights
    template<class Derived>
    void add_weighted_hessian(StaticMatrix<N, N>&               target,
                              const Eigen::MatrixBase<Derived>& weights) const requires(has_hessian);
};

} // namespace fem::continuum

#include "quantity.inl"
