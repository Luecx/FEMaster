#pragma once
// Definitions of Identity. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts the n x n identity matrix.
 *
 * @param graph  Graph to insert into.
 * @param n      Number of rows and columns.
 * @return       Node id of the identity.
 */
constexpr NodeId Identity::make(Graph& graph, Index n) {
    // Shape (n, n)
    auto shape = vector_shape(n);
    shape.push(n);

    return graph.insert(Identity{}, shape);
}

/**
 * @brief Coefficient structure of the identity.
 *
 * Coefficient i of the flat n x n matrix is (row, col) = (i / n, i % n), its
 * value is the Kronecker delta of row and column.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void Identity::sparse(Builder& builder, NodeId self) const {
    // Row length of the matrix
    const Index n = builder.graph().nodes[self].shape.dims[0];

    // delta(row, col) for every flat index
    auto* dst = builder.components(self);
    const Index coefficients = builder.size(self);
    for (Index i = 0; i < coefficients; ++i) dst[i] = {invalid_node, double(i / n == i % n)};
}

} // namespace fem::tensor_expression
