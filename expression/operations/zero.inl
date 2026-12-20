#pragma once
// Definitions of Zero. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts (or reuses) the zero tensor of a shape.
 *
 * @param graph  Graph to insert into.
 * @param shape  Shape of the zero tensor.
 * @return       Node id of the zero tensor.
 */
constexpr NodeId Zero::make(Graph& graph, Dimensions shape) {
    // No operands. Structural CSE returns an existing zero of the same shape
    return graph.insert(Zero{}, shape);
}

/**
 * @brief Coefficient structure of a zero tensor.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void Zero::sparse(Builder& builder, NodeId self) const {
    // Every coefficient is the known constant zero, no value slot is needed
    auto* dst = builder.components(self);
    const Index coefficients = builder.size(self);
    for (Index i = 0; i < coefficients; ++i) dst[i] = {invalid_node, 0.};
}

} // namespace fem::tensor_expression
