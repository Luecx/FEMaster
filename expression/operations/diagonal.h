#pragma once
#include "operation.h"
#include "../graph/model/expression.h"

namespace fem::tensor_expression {

/**
 * @brief Diagonal matrix built from a vector.
 *
 * For a vector a of length n the result is the n x n matrix diag(a). With
 * derivative axes appended, the operand has shape (n, s) and the result
 * (n, n, s), each derivative coefficient is placed on the diagonal.
 */
struct Diagonal : Operation {
    // Length n of the vector (rows and columns of the result)
    Index size = 0;

    constexpr bool operator==(const Diagonal&) const = default;

    // diag(a) with the given result shape
    static constexpr NodeId make(Graph& graph, NodeId a, Dimensions shape, Index size);

    // d(diag(a)) = diag(da)
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // Diagonal coefficients copied, off-diagonal ones are zero
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

// Frontend: diag(a) for a vector a
template<Expr A>
constexpr auto diagonal(A a) {
    static_assert(A::shape::rank == 1);
    using S = Shape<A::size, A::size>;
    return Expression<S>{a.graph, Diagonal::make(*a.graph, a.id, dimensions<S>(), A::size)};
}

} // namespace fem::tensor_expression
