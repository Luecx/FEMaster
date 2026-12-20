#pragma once
// Definitions of UnitDerivative. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts the derivative of a variable with respect to itself.
 *
 * @param graph  Graph to insert into.
 * @param shape  Result shape, i.e. the variable shape appended to itself.
 * @param size   Flat size of the variable.
 * @return       Node id of the unit derivative.
 */
constexpr NodeId UnitDerivative::make(Graph& graph, Dimensions shape, Index size) {
    UnitDerivative op;
    op.size = size;
    return graph.insert(op, shape);
}

/**
 * @brief Coefficient structure of a unit derivative.
 *
 * Flattened, d(v_a)/d(v_b) is a (size x size) identity.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void UnitDerivative::sparse(Builder& builder, NodeId self) const {
    // delta(a, b) for every flat index a * size + b
    auto* dst = builder.components(self);
    const Index coefficients = builder.size(self);
    for (Index i = 0; i < coefficients; ++i) dst[i] = {invalid_node, double(i / size == i % size)};
}

} // namespace fem::tensor_expression
