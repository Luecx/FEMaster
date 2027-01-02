/**
 * @file norm.h
 * @brief Declares the Euclidean norm of a three-vector with its derivatives.
 *
 * @see norm.inl
 * @see quantity.h
 *
 * @author Finn Eggers
 * @date 02.01.2027
 */

#pragma once

#include "../../quantity.h"

namespace fem::continuum {

/**
 * @brief Length r = |x| of a three-vector as a function of N inputs.
 *
 * The derivatives are undefined at x = 0. Construction with Order >= 1 throws
 * `std::domain_error` there; the value alone is always available.
 *
 * @tparam N Number of independent inputs.
 * @tparam Order Highest stored derivative: 0 value, 1 gradient, 2 Hessian.
 */
template<int N = 3, int Order = 0>
struct Norm : Quantity<1, N, Order> {
    using Base = Quantity<1, N, Order>;

    // Uses the three vector components themselves as inputs
    explicit Norm(const Vec3& x) requires(N == 3);

    // Chains the norm with a three-component quantity x(q)
    template<class Input>
    explicit Norm(const Input& x);

private:
    // Identity map of the three vector components
    static Quantity<3, 3, Order> independent(const Vec3& x);
};

} // namespace fem::continuum

#include "norm.inl"
