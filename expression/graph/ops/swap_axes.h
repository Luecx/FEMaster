#pragma once
#include "operation.h"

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

} // namespace fem::tensor_expression
