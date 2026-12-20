#pragma once
// Definitions of Stack. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts a stack of equally shaped tensors.
 *
 * @param graph     Graph to insert into.
 * @param children  Operands in order, all of the same shape s.
 * @param count     Number of operands n.
 * @return          Node id of the stack with shape (n, s).
 */
constexpr NodeId Stack::make(Graph& graph, const NodeId* children, Index count) {
    // At least one operand
    if (count == 0) throw std::logic_error("empty tensor join");

    // All operands share the shape of the first one
    auto shape    = graph.node(children[0]).shape;
    bool all_zero = true;
    for (Index i = 0; i < count; ++i) {
        if (!(graph.node(children[i]).shape == shape)) throw std::logic_error("stack shape mismatch");
        all_zero &= graph.is_zero(children[i]);
    }

    // New leading axis of length count
    shape = append(vector_shape(count), shape);

    // A stack of zeros is zero
    if (all_zero) return Zero::make(graph, shape);

    return graph.insert(Stack{}, shape, children, count);
}

/**
 * @brief Forward derivative of a stack.
 *
 * The new axis is the leading one and derivative axes are appended at the
 * end, so stacking the operand derivatives gives the derivative.
 *
 * @param graph     Graph that owns the node.
 * @param self      This node.
 * @param variable  Differentiation variable.
 * @return          Node id of the derivative.
 */
constexpr NodeId Stack::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    const Index count = graph.node(self).child_count;

    // Operand derivatives (graph construction temporary only)
    std::vector<NodeId> args(count);
    for (Index i = 0; i < count; ++i) args[i] = graph.differentiate(graph.child(self, i), variable);

    return Stack::make(graph, args.data(), count);
}

/**
 * @brief Reverse rule of a stack.
 *
 * Operand i is the contiguous range [i * size(s), (i + 1) * size(s)) of the
 * stack, so its adjoint is the same range of the stack adjoint.
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node.
 */
constexpr void Stack::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    for (Index i = 0; i < graph.node(self).child_count; ++i) {
        const auto c     = graph.child(self, i);
        const auto shape = graph.node(c).shape;

        // Only operands that depend on the variable need an adjoint
        if (adjoints.depends(c)) adjoints.accumulate(c, Slice::make(graph, bar, shape, i * shape.size()));
    }
}

/**
 * @brief Coefficient structure of a stack: the operands one after another.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void Stack::sparse(Builder& builder, NodeId self) const {
    const auto& graph = builder.graph();
    auto*       dst   = builder.components(self);

    // Copy every operand behind the previous one
    Index offset = 0;
    for (Index j = 0; j < graph.nodes[self].child_count; ++j) {
        const auto  c     = graph.child(self, j);
        const auto* a     = builder.components(c);
        const Index count = builder.size(c);
        for (Index k = 0; k < count; ++k) dst[offset++] = a[k];
    }
}

} // namespace fem::tensor_expression
