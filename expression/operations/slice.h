#pragma once
#include "operation.h"
#include "../graph/model/expression.h"

namespace fem::tensor_expression {

/**
 * @brief Contiguous range of the flat coefficients of a tensor.
 *
 * The result consists of the coefficients [start, start + size(shape)) of the
 * flat operand, viewed with the given shape.
 */
struct Slice : Operation {
    // First flat coefficient of the operand
    Index start = 0;

    constexpr bool operator==(const Slice&) const = default;

    // a[start, start + size(shape)) with the given shape
    static constexpr NodeId make(Graph& graph, NodeId a, Dimensions shape, Index start);

    // d(slice(a)) = slice(da), start scaled by the variable size
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // abar += bar padded with zeros to the operand size
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // c_i = a_(start + i)
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

// Frontend: flat coefficients [Start, Start + Count) as a vector
template<Index Start, Index Count, Expr A>
constexpr auto slice(A a) {
    static_assert(Start + Count <= A::size);
    using S = Shape<Count>;
    return Expression<S>{a.graph, Slice::make(*a.graph, a.id, dimensions<S>(), Start)};
}

// Frontend: flat coefficient I as a scalar
template<Index I, Expr A>
constexpr auto at(A a) {
    static_assert(I < A::size);
    return Expression<Shape<>>{a.graph, Slice::make(*a.graph, a.id, {}, I)};
}

} // namespace fem::tensor_expression
