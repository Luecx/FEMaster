#pragma once
#include "scalar_function.h"

namespace fem::tensor_expression {

/**
 * @brief Sine of a scalar.
 *
 * f(a) = sin(a),  f'(a) = cos(a).
 */
struct Sin : ScalarFunction<Sin> {
    constexpr bool operator==(const Sin&) const = default;

    // f'(a) = cos(a)
    constexpr NodeId factor(Graph& graph, NodeId self, NodeId a) const;


    // f(x)
    static double value(double x);
};

// Frontend: sin(a) of a scalar expression
template<Expr A>
constexpr auto sin(A a) { return Sin::expression(a); }

} // namespace fem::tensor_expression
