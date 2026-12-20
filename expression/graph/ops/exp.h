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

    // Scalar graph node of f(a)
    template<class Scalar>
    Index scalar(Scalar& scalar, Index a) const;

    // f(x)
    static double value(double x);
};

} // namespace fem::tensor_expression
