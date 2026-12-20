#pragma once
// Definitions of Diagonal. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts a diagonal matrix.
 *
 * @param graph  Graph to insert into.
 * @param a      Vector operand (possibly with trailing derivative axes).
 * @param shape  Result shape (size, size, ...).
 * @param size   Length of the vector.
 * @return       Node id of diag(a).
 */
constexpr NodeId Diagonal::make(Graph& graph, NodeId a, Dimensions shape, Index size) {
    // diag(0) = 0
    if (graph.is_zero(a)) return Zero::make(graph, shape);

    Diagonal op;
    op.size = size;
    return graph.insert(op, shape, {a});
}

/**
 * @brief Forward derivative of a diagonal matrix: d(diag(a)) = diag(da).
 *
 * @param graph     Graph that owns the node.
 * @param self      This node.
 * @param variable  Differentiation variable.
 * @return          Node id of the derivative.
 */
constexpr NodeId Diagonal::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    // Own shape followed by the variable shape
    const auto result = append(graph.node(self).shape, graph.node(variable).shape);

    // Same placement for every derivative coefficient
    return Diagonal::make(graph, graph.differentiate(graph.child(self, 0), variable), result, size);
}

/**
 * @brief Coefficient structure of a diagonal matrix.
 *
 * The flat result index i is split into (row, col, k), where k runs over the
 * trailing (derivative) coefficients with stride = size(shape) / size^2.
 * Diagonal entries copy coefficient row * stride + k of the operand.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void Diagonal::sparse(Builder& builder, NodeId self) const {
    // Number of coefficients and of trailing coefficients per matrix entry
    const Index coefficients = builder.size(self);
    const Index stride       = coefficients / (size * size);

    auto* dst = builder.components(self);
    for (Index i = 0; i < coefficients; ++i) {
        // Matrix entry and trailing coefficient
        const Index row = (i / stride) / size;
        const Index col = (i / stride) % size;
        const Index k   = i % stride;

        // Off-diagonal entries are the known constant zero
        dst[i] = row == col ? builder.child(self, 0, row * stride + k) : typename Builder::Component{};
    }
}

} // namespace fem::tensor_expression
