#pragma once
#include "operation.h"

namespace fem::tensor_expression {

/**
 * @brief Concatenation of tensors along one axis.
 *
 * All operands have the same rank and agree in every dimension except the
 * concatenation axis. Any number of operands forms a single graph node, so a
 * block matrix is one node regardless of its number of blocks.
 */
struct Concatenate : Operation {
    // Joined axis
    Index axis = 0;

    constexpr bool operator==(const Concatenate&) const = default;

    // concat(children[0..count), axis)
    static constexpr NodeId make(Graph& graph, const NodeId* children, Index count, Index axis);

    // d(concat(a_i)) = concat(da_i) along the same axis
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // Every operand receives its block of the adjoint
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // Index mapping into the operand that owns the coefficient
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

} // namespace fem::tensor_expression
