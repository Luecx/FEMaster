#pragma once
#include "scalar_function.h"

namespace fem::tensor_expression {

/**
 * @brief Cosine of a scalar.
 *
 * f(a) = cos(a),  f'(a) = -sin(a).
 */
struct Cos : ScalarFunction<Cos> {
    constexpr bool operator==(const Cos&) const = default;

    // f'(a) = -sin(a)
    constexpr NodeId factor(Graph& graph, NodeId self, NodeId a) const;

    // Own reverse rule (sign outside of the product)
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;


    // f(x)
    static double value(double x);
};

// Frontend: cos(a) of a scalar expression
template<Expr A>
constexpr auto cos(A a) { return Cos::expression(a); }

} // namespace fem::tensor_expression
