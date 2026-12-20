#pragma once
#include "scalar_function.h"

namespace fem::tensor_expression {

/**
 * @brief Square root of a scalar.
 *
 * f(a) = sqrt(a),  f'(a) = 0.5 / sqrt(a).
 */
struct Sqrt : ScalarFunction<Sqrt> {
    constexpr bool operator==(const Sqrt&) const = default;

    // f'(a) = 0.5 * 1/sqrt(a)
    constexpr NodeId factor(Graph& graph, NodeId self, NodeId a) const;


    // f(x)
    static double value(double x);
};

// Frontend: sqrt(a) of a scalar expression
template<Expr A>
constexpr auto sqrt(A a) { return Sqrt::expression(a); }

} // namespace fem::tensor_expression
