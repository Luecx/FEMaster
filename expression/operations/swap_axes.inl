#pragma once
// Definitions of SwapAxes. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts an axis exchange.
 *
 * @param graph   Graph to insert into.
 * @param a       Operand.
 * @param shape   Result shape (operand shape with both axes exchanged).
 * @param first   First axis.
 * @param second  Second axis.
 * @return        Node id of the permuted tensor.
 */
constexpr NodeId SwapAxes::make(Graph& graph, NodeId a, Dimensions shape, Index first, Index second) {
    // A permuted zero is zero
    if (graph.is_zero(a)) return Zero::make(graph, shape);

    SwapAxes op;
    op.first  = first;
    op.second = second;
    return graph.insert(op, shape, {a});
}

/**
 * @brief Inserts the transpose of a matrix.
 *
 * @param graph  Graph to insert into.
 * @param a      Matrix operand.
 * @return       Node id of a^T.
 */
constexpr NodeId SwapAxes::transpose(Graph& graph, NodeId a) {
    // Only defined for rank two
    auto shape = graph.node(a).shape;
    if (shape.rank != 2) throw std::logic_error("pullback transpose requires a matrix");

    // (m, n) -> (n, m)
    std::swap(shape.dims[0], shape.dims[1]);
    return SwapAxes::make(graph, a, shape, 0, 1);
}

/**
 * @brief Forward derivative of an axis exchange.
 *
 * Derivative axes are appended behind all tensor axes, so exchanging the same
 * two (leading) axes of the operand derivative gives the derivative.
 *
 * @param graph     Graph that owns the node.
 * @param self      This node.
 * @param variable  Differentiation variable.
 * @return          Node id of the derivative.
 */
constexpr NodeId SwapAxes::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    // Own shape followed by the variable shape
    const auto result = append(graph.node(self).shape, graph.node(variable).shape);

    // Same permutation of the operand derivative
    return SwapAxes::make(graph, graph.differentiate(graph.child(self, 0), variable), result, first, second);
}

/**
 * @brief Reverse rule of an axis exchange.
 *
 * The permutation is orthogonal and self-inverse: abar += swap(bar).
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node.
 */
constexpr void SwapAxes::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Swap the adjoint back into the operand shape
    const auto a = graph.child(self, 0);
    adjoints.accumulate(a, SwapAxes::make(graph, bar, graph.node(a).shape, first, second));
}

/**
 * @brief Coefficient structure of an axis exchange.
 *
 * The flat result index i is decomposed into coordinates of the result shape.
 * Exchanging the two coordinates gives the coordinates in the operand, which
 * are recomposed into its flat index.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void SwapAxes::sparse(Builder& builder, NodeId self) const {
    const auto& graph = builder.graph();

    // Result shape and operand shape
    const auto& shape = graph.nodes[self].shape;
    const auto& in    = graph.nodes[graph.child(self, 0)].shape;

    auto* dst = builder.components(self);
    const Index coefficients = builder.size(self);
    for (Index i = 0; i < coefficients; ++i) {
        // Coordinates of i in the result (row-major, last axis fastest)
        Index remaining = i;
        std::array<Index, Dimensions::max_rank> coordinates{};
        for (Index j = shape.rank; j-- > 0;) {
            coordinates[j] = remaining % shape.dims[j];
            remaining     /= shape.dims[j];
        }

        // Same coordinates in the operand
        std::swap(coordinates[first], coordinates[second]);

        // Flat operand index
        Index source = 0;
        for (Index j = 0; j < in.rank; ++j) source = source * in.dims[j] + coordinates[j];

        dst[i] = builder.child(self, 0, source);
    }
}

} // namespace fem::tensor_expression
