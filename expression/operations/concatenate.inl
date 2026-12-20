#pragma once
// Definitions of Concatenate. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts the concatenation of tensors along one axis.
 *
 * The result shape equals the operand shape, except along axis, where the
 * dimensions of all operands are summed.
 *
 * @param graph     Graph to insert into.
 * @param children  Operands in order.
 * @param count     Number of operands.
 * @param axis      Concatenation axis.
 * @return          Node id of the concatenation.
 */
constexpr NodeId Concatenate::make(Graph& graph, const NodeId* children, Index count, Index axis) {
    // At least one operand
    if (count == 0) throw std::logic_error("empty tensor join");

    // Shape of the first operand, axis must exist
    auto shape = graph.node(children[0]).shape;
    if (axis >= shape.rank) throw std::logic_error("invalid concatenation axis");

    // Sum the joined dimension, check all others
    shape.dims[axis] = 0;
    bool all_zero = true;
    for (Index i = 0; i < count; ++i) {
        const auto t = graph.node(children[i]).shape;
        if (shape.rank != t.rank) throw std::logic_error("concat rank mismatch");
        for (Index j = 0; j < shape.rank; ++j)
            if (j != axis && shape.dims[j] != t.dims[j]) throw std::logic_error("concat shape mismatch");
        shape.dims[axis] += t.dims[axis];
        all_zero         &= graph.is_zero(children[i]);
    }

    // Concatenated zeros are zero. Single zero blocks stay (they are free)
    if (all_zero) return Zero::make(graph, shape);

    Concatenate op;
    op.axis = axis;
    return graph.insert(op, shape, children, count);
}

/**
 * @brief Forward derivative of a concatenation.
 *
 * Derivative axes are appended at the end, so the concatenation axis of the
 * operand derivatives is unchanged: d(concat(a_i)) = concat(da_i).
 *
 * @param graph     Graph that owns the node.
 * @param self      This node.
 * @param variable  Differentiation variable.
 * @return          Node id of the derivative.
 */
constexpr NodeId Concatenate::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    const Index count = graph.node(self).child_count;

    // Operand derivatives. A temporary during graph construction only, there
    // is no allocation in the generated kernel
    std::vector<NodeId> args(count);
    for (Index i = 0; i < count; ++i) args[i] = graph.differentiate(graph.child(self, i), variable);

    return Concatenate::make(graph, args.data(), count, axis);
}

/**
 * @brief Reverse rule of a concatenation.
 *
 * Every operand receives its block of the adjoint. For axis 0 the blocks are
 * contiguous flat ranges. For other axes the joined axis is first swapped to
 * the front, the block is sliced and swapped back.
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node.
 */
constexpr void Concatenate::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto&       graph = adjoints.graph();
    const auto& node  = graph.node(self);

    // Flat offset of the current block (in the front-swapped layout)
    Index offset = 0;
    for (Index i = 0; i < node.child_count; ++i) {
        const auto c     = graph.child(self, i);
        auto       shape = graph.node(c).shape;

        if (adjoints.depends(c)) {
            if (axis == 0) {
                // Leading axis: the block is a contiguous range
                adjoints.accumulate(c, Slice::make(graph, bar, shape, offset));
            } else {
                // Move the joined axis to the front of the adjoint
                auto joined = node.shape;
                std::swap(joined.dims[0], joined.dims[axis]);
                auto reordered = SwapAxes::make(graph, bar, joined, 0, axis);

                // Slice the block in the swapped layout
                auto original = shape;
                std::swap(shape.dims[0], shape.dims[axis]);
                auto part = Slice::make(graph, reordered, shape, offset);

                // Swap back into the operand layout
                adjoints.accumulate(c, SwapAxes::make(graph, part, original, 0, axis));
            }
        }

        // Swapping does not change the size of the block
        offset += shape.size();
    }
}

/**
 * @brief Coefficient structure of a concatenation.
 *
 * With inner = product of the dimensions behind axis, one "row" of the result
 * holds dims[axis] * inner coefficients. Each operand j contributes a block
 * of width dims_j[axis] * inner to every row. The coefficient is found by
 * walking the blocks of its row.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void Concatenate::sparse(Builder& builder, NodeId self) const {
    const auto& graph = builder.graph();
    const auto& node  = graph.nodes[self];

    // Coefficients behind the joined axis and length of one row
    Index inner = 1;
    for (Index j = axis + 1; j < node.shape.rank; ++j) inner *= node.shape.dims[j];
    const Index row_size = node.shape.dims[axis] * inner;

    auto* dst = builder.components(self);
    const Index coefficients = builder.size(self);
    for (Index i = 0; i < coefficients; ++i) {
        // Row and position within the row
        const Index row    = i / row_size;
        Index       within = i % row_size;

        // Find the operand block that holds this position
        bool found = false;
        for (Index j = 0; j < node.child_count && !found; ++j) {
            const Index width = graph.nodes[graph.child(self, j)].shape.dims[axis] * inner;
            if (within < width) {
                dst[i] = builder.child(self, j, row * width + within);
                found  = true;
            } else {
                within -= width;
            }
        }
        if (!found) throw std::logic_error("invalid concatenation index");
    }
}

} // namespace fem::tensor_expression
