#pragma once
#include "operation.h"
#include "../graph/model/expression.h"
#include "common_graph.h"
#include "shape_of.h"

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

// Frontend: concatenation along Axis (one graph node for any number of operands)
template<Index Axis, Expr A, Expr... B>
constexpr auto concatenate(A a, B... b) {
    // Static result shape: joined dimension summed, all others equal
    constexpr auto shape = [] {
        auto s = dimensions<typename A::shape>();
        static_assert(Axis < A::shape::rank);
        const auto append_shape = [&](Dimensions t) {
            if (t.rank != s.rank) throw std::logic_error("concat rank mismatch");
            for (Index i = 0; i < s.rank; ++i)
                if (i != Axis && s.dims[i] != t.dims[i]) throw std::logic_error("concat shape mismatch");
            s.dims[Axis] += t.dims[Axis];
        };
        (append_shape(dimensions<typename B::shape>()), ...);
        return s;
    }();
    auto& g = common_graph(a, b...);
    const std::array<NodeId, 1 + sizeof...(B)> ids{a.id, b.id...};
    return Expression<ShapeOf<shape>>{&g, Concatenate::make(g, ids.data(), ids.size(), Axis)};
}

// Frontend: blocks side by side / blocks on top of each other
template<Expr... A> constexpr auto block_row(A... a) { return concatenate<1>(a...); }
template<Expr... A> constexpr auto block_matrix(A... a) { return concatenate<0>(a...); }

} // namespace fem::tensor_expression
