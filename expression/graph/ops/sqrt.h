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

    // Scalar graph node of f(a)
    template<class Scalar>
    Index scalar(Scalar& scalar, Index a) const;

    // f(x)
    static double value(double x);
};

} // namespace fem::tensor_expression
