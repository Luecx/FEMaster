#pragma once
// Definitions of Symmetric. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts a symmetrized matrix (upper triangle mirrored).
 *
 * @param graph  Graph to insert into.
 * @param a      Square matrix operand (possibly with trailing derivative axes).
 * @param shape  Result shape (size, size, ...).
 * @param size   Number of rows and columns.
 * @return       Node id of sym(a).
 */
constexpr NodeId Symmetric::make(Graph& graph, NodeId a, Dimensions shape, Index size) {
    // sym(0) = 0
    if (graph.is_zero(a)) return Zero::make(graph, shape);

    Symmetric op;
    op.size = size;
    return graph.insert(op, shape, {a});
}

/**
 * @brief Forward derivative: d(sym(a)) = sym(da).
 *
 * @param graph     Graph that owns the node.
 * @param self      This node.
 * @param variable  Differentiation variable.
 * @return          Node id of the derivative.
 */
constexpr NodeId Symmetric::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    // Own shape followed by the variable shape
    const auto result = append(graph.node(self).shape, graph.node(variable).shape);

    // Same mirroring for every derivative coefficient
    return Symmetric::make(graph, graph.differentiate(graph.child(self, 0), variable), result, size);
}

/**
 * @brief Coefficient structure of a symmetrized matrix.
 *
 * As for Diagonal, i is split into (row, col, k). Every entry forwards the
 * operand entry (min(row, col), max(row, col)), so both triangles share the
 * slots of the upper triangle.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void Symmetric::sparse(Builder& builder, NodeId self) const {
    // Number of coefficients and of trailing coefficients per matrix entry
    const Index coefficients = builder.size(self);
    const Index stride       = coefficients / (size * size);

    auto* dst = builder.components(self);
    for (Index i = 0; i < coefficients; ++i) {
        // Matrix entry and trailing coefficient
        const Index row = (i / stride) / size;
        const Index col = (i / stride) % size;
        const Index k   = i % stride;

        // Always read the upper triangle
        dst[i] = builder.child(self, 0, (std::min(row, col) * size + std::max(row, col)) * stride + k);
    }
}

} // namespace fem::tensor_expression
