#pragma once
#include "operation.h"
#include "../graph/model/expression.h"

namespace fem::tensor_expression {

/**
 * @brief Symmetric matrix from the upper triangle of a square matrix.
 *
 * Entry (r, c) of the result is entry (min(r, c), max(r, c)) of the operand.
 * Only the upper triangle is ever demanded, which is why Hessians built with
 * this operation never compute their lower half.
 */
struct Symmetric : Operation {
    // Number of rows and columns
    Index size = 0;

    constexpr bool operator==(const Symmetric&) const = default;

    // sym(a) with the given result shape
    static constexpr NodeId make(Graph& graph, NodeId a, Dimensions shape, Index size);

    // d(sym(a)) = sym(da)
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // Lower triangle forwards the mirrored upper triangle
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

// Frontend: square matrix with the upper triangle mirrored
template<Expr A>
constexpr auto symmetric(A a) {
    using S = typename A::shape;
    static_assert(S::rank == 2 && S::dims[0] == S::dims[1]);
    return Expression<S>{a.graph, Symmetric::make(*a.graph, a.id, dimensions<S>(), S::dims[0])};
}

} // namespace fem::tensor_expression
