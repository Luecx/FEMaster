#pragma once
#include "scalar_function.h"

namespace fem::tensor_expression {

/**
 * @brief Exponential of a scalar.
 *
 * f(a) = exp(a),  f'(a) = exp(a).
 */
struct Exp : ScalarFunction<Exp> {
    constexpr bool operator==(const Exp&) const = default;

    // f'(a) = the node itself
    constexpr NodeId factor(Graph& graph, NodeId self, NodeId a) const;


    // f(x)
    static double value(double x);
};

// Frontend: exp(a) of a scalar expression
template<Expr A>
constexpr auto exp(A a) { return Exp::expression(a); }

} // namespace fem::tensor_expression
