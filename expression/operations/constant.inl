#pragma once
// Definitions of Constant. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts a constant tensor.
 *
 * @param graph  Graph to insert into.
 * @param shape  Shape of the tensor.
 * @param value  Value of every coefficient.
 * @return       Node id of the constant (a Zero node for value zero).
 */
constexpr NodeId Constant::make(Graph& graph, Dimensions shape, double value) {
    // Zero is a separate operation, so zero folding only has to test Zero
    if (value == 0) return Zero::make(graph, shape);

    // Equal value and shape give the same node
    Constant op;
    op.value = value;
    return graph.insert(op, shape);
}

/**
 * @brief Coefficient structure of a constant tensor.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void Constant::sparse(Builder& builder, NodeId self) const {
    // Known constant in every coefficient
    auto* dst = builder.components(self);
    const Index coefficients = builder.size(self);
    for (Index i = 0; i < coefficients; ++i) dst[i] = {invalid_node, value};
}

} // namespace fem::tensor_expression
