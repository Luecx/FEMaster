#pragma once
// Definitions of Negate. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts the negation of a tensor.
 *
 * @param graph  Graph to insert into.
 * @param a      Operand.
 * @return       Node id of -a.
 */
constexpr NodeId Negate::make(Graph& graph, NodeId a) {
    // -0 = 0
    if (graph.is_zero(a)) return a;

    // -(-x) = x
    if (graph.is<Negate>(a)) return graph.child(a, 0);

    return graph.insert(Negate{}, graph.node(a).shape, {a});
}

/**
 * @brief Forward derivative of a negation: d(-a)/dv = -da/dv.
 *
 * @param graph     Graph that owns the node.
 * @param self      This node.
 * @param variable  Differentiation variable.
 * @return          Node id of the derivative.
 */
constexpr NodeId Negate::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    // Negated operand derivative
    return Negate::make(graph, graph.differentiate(graph.child(self, 0), variable));
}

/**
 * @brief Reverse rule of a negation: abar += -cbar.
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node.
 */
constexpr void Negate::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Negated adjoint into the operand
    adjoints.accumulate(graph.child(self, 0), Negate::make(graph, bar));
}

/**
 * @brief Coefficient structure of a negation: c_i = -1 * a_i.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void Negate::sparse(Builder& builder, NodeId self) const {
    const auto& graph = builder.graph();

    // Operand and result coefficients
    const auto* a   = builder.components(graph.child(self, 0));
    auto*       dst = builder.components(self);

    // c_i = -a_i. A pure scaling, the builder fuses scaling chains
    const Index coefficients = builder.size(self);
    for (Index i = 0; i < coefficients; ++i) {
        typename Builder::Sum sum;
        sum.linear(a[i], -1.);
        dst[i] = builder.materialize(sum);
    }
}

} // namespace fem::tensor_expression
