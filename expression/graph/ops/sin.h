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

    // Scalar graph node of f(a)
    template<class Scalar>
    Index scalar(Scalar& scalar, Index a) const;

    // f(x)
    static double value(double x);
};

} // namespace fem::tensor_expression
