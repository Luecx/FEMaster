#pragma once
#include "operation.h"

namespace fem::tensor_expression {

/**
 * @brief Stack of equally shaped tensors along a new leading axis.
 *
 * For n operands of shape s the result has shape (n, s). Any number of
 * operands forms a single graph node.
 */
struct Stack : Operation {
    constexpr bool operator==(const Stack&) const = default;

    // stack(children[0..count))
    static constexpr NodeId make(Graph& graph, const NodeId* children, Index count);

    // d(stack(a_i)) = stack(da_i)
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // Operand i receives the i-th slice of the adjoint
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // The operands are copied one after another
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

} // namespace fem::tensor_expression
