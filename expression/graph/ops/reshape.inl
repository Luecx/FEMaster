#pragma once
// Definitions of Reshape. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts a reshape of a tensor.
 *
 * @param graph  Graph to insert into.
 * @param a      Operand.
 * @param shape  New shape, same number of coefficients as a.
 * @return       Node id of the reshaped tensor (a itself for an equal shape).
 */
constexpr NodeId Reshape::make(Graph& graph, NodeId a, Dimensions shape) {
    // Only the shape changes, never the number of coefficients
    if (graph.node(a).shape.size() != shape.size())
        throw std::logic_error("reshape size mismatch");

    // A reshaped zero is a zero of the new shape
    if (graph.is_zero(a)) return Zero::make(graph, shape);

    // Nothing to do for an unchanged shape
    if (graph.node(a).shape == shape) return a;

    return graph.insert(Reshape{}, shape, {a});
}

/**
 * @brief Forward derivative of a reshape.
 *
 * Derivative axes are appended behind the tensor axes. Since storage is flat
 * and row-major, the derivative of the operand only needs the new leading
 * axes: d(reshape(a))/dv = reshape(da/dv) with shape (shape(self), shape(v)).
 *
 * @param graph     Graph that owns the node.
 * @param self      This node.
 * @param variable  Differentiation variable.
 * @return          Node id of the derivative.
 */
constexpr NodeId Reshape::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    // Result shape: own shape followed by the variable shape
    const auto result = append(graph.node(self).shape, graph.node(variable).shape);

    // Reshape of the operand derivative
    return Reshape::make(graph, graph.differentiate(graph.child(self, 0), variable), result);
}

/**
 * @brief Reverse rule of a reshape: the adjoint is reshaped back.
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node.
 */
constexpr void Reshape::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Operand and its shape
    const auto a = graph.child(self, 0);

    // Same coefficients, original shape
    adjoints.accumulate(a, Reshape::make(graph, bar, graph.node(a).shape));
}

/**
 * @brief Coefficient structure of a reshape: a plain copy.
 *
 * Copies only forward the coefficient. No runtime view and no temporary is
 * created, equal slots prove equal values.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void Reshape::sparse(Builder& builder, NodeId self) const {
    const auto& graph = builder.graph();

    // Operand and result coefficients
    const auto* a   = builder.components(graph.child(self, 0));
    auto*       dst = builder.components(self);

    // Flat storage is unchanged
    const Index coefficients = builder.size(self);
    for (Index i = 0; i < coefficients; ++i) dst[i] = a[i];
}

} // namespace fem::tensor_expression
