#pragma once
#include "operation.h"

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

} // namespace fem::tensor_expression
