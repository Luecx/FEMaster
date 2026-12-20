#pragma once
#include "operation.h"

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

} // namespace fem::tensor_expression
