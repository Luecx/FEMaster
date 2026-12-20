#pragma once
#include "operation.h"
#include "../graph/model/expression.h"
#include "common_graph.h"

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

// Frontend: stack equally shaped expressions along a new leading axis
template<Expr A, Expr... B>
constexpr auto stack(A a, B... b) {
    static_assert((std::same_as<typename A::shape, typename B::shape> && ...));
    using S = append_shape<Shape<1 + sizeof...(B)>, typename A::shape>;
    auto& g = common_graph(a, b...);
    const std::array<NodeId, 1 + sizeof...(B)> ids{a.id, b.id...};
    return Expression<S>{&g, Stack::make(g, ids.data(), ids.size())};
}

} // namespace fem::tensor_expression
