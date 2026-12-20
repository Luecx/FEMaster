#pragma once
#include "operation.h"
#include "../graph/model/expression.h"
#include "shape_of.h"

namespace fem::tensor_expression {

/**
 * @brief Exchange of two axes of a tensor (transpose for matrices).
 */
struct SwapAxes : Operation {
    // The two exchanged axes
    Index first  = 0;
    Index second = 0;

    constexpr bool operator==(const SwapAxes&) const = default;

    // a with axes first and second exchanged; shape is the swapped shape
    static constexpr NodeId make(Graph& graph, NodeId a, Dimensions shape, Index first, Index second);

    // Matrix transpose, used by reverse rules of products
    static constexpr NodeId transpose(Graph& graph, NodeId a);

    // Derivative axes stay behind the tensor axes, so the same swap applies
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // A swap is its own inverse
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // Index permutation of the coefficients
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

// Frontend: exchange axes First and Second
template<Index First, Index Second, Expr A>
constexpr auto swap_axes(A a) {
    static_assert(First < A::shape::rank && Second < A::shape::rank);
    constexpr auto shape = [] {
        auto s = dimensions<typename A::shape>();
        std::swap(s.dims[First], s.dims[Second]);
        return s;
    }();
    return Expression<ShapeOf<shape>>{a.graph, SwapAxes::make(*a.graph, a.id, shape, First, Second)};
}

// Frontend: transpose of a matrix
template<Expr A>
constexpr auto transpose(A a) {
    static_assert(A::shape::rank == 2);
    return swap_axes<0, 1>(a);
}

} // namespace fem::tensor_expression
