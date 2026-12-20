#pragma once
// Definitions of Add. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts the sum of two tensors.
 *
 * Zero operands are folded, so derivatives of sums only contain the terms
 * that actually depend on the variable.
 *
 * @param graph  Graph to insert into.
 * @param a      Left operand.
 * @param b      Right operand, same shape as a.
 * @return       Node id of a + b.
 */
constexpr NodeId Add::make(Graph& graph, NodeId a, NodeId b) {
    // Operands must have identical shapes, there is no broadcasting
    if (!(graph.node(a).shape == graph.node(b).shape))
        throw std::logic_error("add shape mismatch");

    // 0 + b = b and a + 0 = a
    if (graph.is_zero(a)) return b;
    if (graph.is_zero(b)) return a;

    return graph.insert(Add{}, graph.node(a).shape, {a, b});
}

/**
 * @brief Forward derivative of a sum.
 *
 * d(a + b)/dv = da/dv + db/dv. Add::make removes independent (zero) terms.
 *
 * @param graph     Graph that owns the node.
 * @param self      This node.
 * @param variable  Differentiation variable.
 * @return          Node id of the derivative.
 */
constexpr NodeId Add::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    // Sum of both operand derivatives
    return Add::make(graph,
                     graph.differentiate(graph.child(self, 0), variable),
                     graph.differentiate(graph.child(self, 1), variable));
}

/**
 * @brief Reverse rule of a sum.
 *
 * For c = a + b the Jacobians are identities, so abar += cbar, bbar += cbar.
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node.
 */
constexpr void Add::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Both operands receive the unchanged adjoint
    adjoints.accumulate(graph.child(self, 0), bar);
    adjoints.accumulate(graph.child(self, 1), bar);
}

/**
 * @brief Coefficient structure of a sum.
 *
 * Every coefficient is the linear combination c_i = 1 * a_i + 1 * b_i. The
 * local sum merges equal slots and drops known zeros.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void Add::sparse(Builder& builder, NodeId self) const {
    const auto& graph = builder.graph();

    // Operand and result coefficients
    const auto* a   = builder.components(graph.child(self, 0));
    const auto* b   = builder.components(graph.child(self, 1));
    auto*       dst = builder.components(self);

    // c_i = a_i + b_i
    const Index coefficients = builder.size(self);
    for (Index i = 0; i < coefficients; ++i) {
        typename Builder::Sum sum;
        sum.linear(a[i], 1.);
        sum.linear(b[i]);
        dst[i] = builder.materialize(sum);
    }
}

} // namespace fem::tensor_expression
