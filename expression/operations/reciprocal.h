#pragma once
#include "scalar_function.h"

namespace fem::tensor_expression {

/**
 * @brief Reciprocal 1 / a of a scalar.
 *
 * f(a) = 1 / a,  f'(a) = -1 / a^2.
 */
struct Reciprocal : ScalarFunction<Reciprocal> {
    constexpr bool operator==(const Reciprocal&) const = default;

    // f'(a) = -(1/a)^2
    constexpr NodeId factor(Graph& graph, NodeId self, NodeId a) const;

    // Own reverse rule (sign outside of the product)
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // 1 / c for a nonzero constant c
    constexpr bool fold(const double* in, double* out) const;


    // f(x)
    static double value(double x);
};

// Frontend: reciprocal(a) of a scalar expression
template<Expr A>
constexpr auto reciprocal(A a) { return Reciprocal::expression(a); }

} // namespace fem::tensor_expression
