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

    // Scalar graph node of f(a)
    template<class Scalar>
    Index scalar(Scalar& scalar, Index a) const;

    // f(x)
    static double value(double x);
};

} // namespace fem::tensor_expression
