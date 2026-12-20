#pragma once
// Definitions of Slice. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts a contiguous flat slice of a tensor.
 *
 * @param graph  Graph to insert into.
 * @param a      Operand.
 * @param shape  Shape of the slice.
 * @param start  First flat coefficient of a.
 * @return       Node id of the slice.
 */
constexpr NodeId Slice::make(Graph& graph, NodeId a, Dimensions shape, Index start) {
    // The range must lie inside the operand
    if (start + shape.size() > graph.node(a).shape.size())
        throw std::logic_error("slice out of range");

    // A slice of zero is zero
    if (graph.is_zero(a)) return Zero::make(graph, shape);

    Slice op;
    op.start = start;
    return graph.insert(op, shape, {a});
}

/**
 * @brief Forward derivative of a slice.
 *
 * Every coefficient of the operand derivative carries size(v) trailing
 * derivative coefficients. The slice of the derivative therefore starts at
 * start * size(v) and has shape (shape(self), shape(v)).
 *
 * @param graph     Graph that owns the node.
 * @param self      This node.
 * @param variable  Differentiation variable.
 * @return          Node id of the derivative.
 */
constexpr NodeId Slice::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    // Variable shape and result shape
    const auto vs     = graph.node(variable).shape;
    const auto result = append(graph.node(self).shape, vs);

    // Same range, scaled by the number of derivative coefficients
    return Slice::make(graph, graph.differentiate(graph.child(self, 0), variable), result, start * vs.size());
}

/**
 * @brief Reverse rule of a slice.
 *
 * The adjoint of a slice is the adjoint of the selected range, zero elsewhere:
 * abar += reshape(concat(0_start, flat(bar), 0_suffix), shape(a)).
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node.
 */
constexpr void Slice::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Operand and sizes of the three flat parts
    const auto  a      = graph.child(self, 0);
    const auto  as     = graph.node(a).shape;
    const Index size   = graph.node(self).shape.size();
    const Index suffix = as.size() - start - size;

    // Leading zeros, the flat adjoint, trailing zeros
    std::array<NodeId, 3> parts{};
    Index count = 0;
    if (start)  parts[count++] = Zero::make(graph, vector_shape(start));
    parts[count++] = Reshape::make(graph, bar, vector_shape(size));
    if (suffix) parts[count++] = Zero::make(graph, vector_shape(suffix));

    // Join and restore the operand shape
    adjoints.accumulate(a, Reshape::make(graph, Concatenate::make(graph, parts.data(), count, 0), as));
}

/**
 * @brief Coefficient structure of a slice: a copy with offset.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void Slice::sparse(Builder& builder, NodeId self) const {
    const auto& graph = builder.graph();

    // Operand and result coefficients
    const auto* a   = builder.components(graph.child(self, 0));
    auto*       dst = builder.components(self);

    // c_i = a_(start + i)
    const Index coefficients = builder.size(self);
    for (Index i = 0; i < coefficients; ++i) dst[i] = a[i + start];
}

} // namespace fem::tensor_expression
