#pragma once
#include "scalar_function.h"

namespace fem::tensor_expression {

/**
 * @brief Common base of the Rodrigues coefficients of SO(3) rotations.
 *
 * For a rotation vector theta and x = theta . theta the rotation matrix is
 *
 *     R = I + sinc2(x) [theta]_x + cosc2(x) [theta]_x^2,
 *     sinc2(x) = sin(sqrt(x)) / sqrt(x),   cosc2(x) = (1 - cos(sqrt(x))) / x
 *
 * Both are smooth in x, also at x = 0 (see rodrigues_coefficient). order is
 * the derivative order with respect to x, and the derivative of order k is
 * the same coefficient with order k + 1. Orders up to two are implemented.
 *
 * @tparam Derived  Concrete coefficient (CRTP).
 * @tparam Sinc     true for sinc2, false for cosc2.
 */
template<class Derived, bool Sinc>
struct Rodrigues : ScalarFunction<Derived> {
    // Derivative order with respect to x
    Index order = 0;

    constexpr bool operator==(const Rodrigues&) const = default;

    // Coefficient of the given order at x = a
    static constexpr NodeId make(Graph& graph, NodeId a, Index order = 0);

    // f'(x) = same coefficient with order + 1
    constexpr NodeId factor(Graph& graph, NodeId self, NodeId a) const;

    // Scalar graph node of the coefficient
    template<class Scalar>
    Index scalar(Scalar& scalar, Index a) const;

    // Numerical coefficient (series near zero)
    double value(double x) const;
};

} // namespace fem::tensor_expression
