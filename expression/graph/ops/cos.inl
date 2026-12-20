#pragma once
// Definitions of Cos. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Derivative factor of cos(a).
 *
 * d cos(a) / da = -sin(a).
 *
 * @param graph  Graph that owns the node.
 * @param self   This node f(a).
 * @param a      Argument node.
 * @return       Node id of f'(a).
 */
constexpr NodeId Cos::factor(Graph& graph, NodeId self, NodeId a) const {
    (void) self;

    // f'(a) = -sin(a)
    return Negate::make(graph, Sin::make(graph, a));
}

/**
 * @brief Reverse rule of cos(a).
 *
 * abar += -(bar * sin(a)). The sign is applied outside of the
 * product, so no separate negated factor node is created.
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node (scalar).
 */
constexpr void Cos::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Argument
    const auto a = graph.child(self, 0);

    // Negated, scaled sine
    adjoints.accumulate(a, Negate::make(graph, Hadamard::make(graph, bar, Sin::make(graph, a))));
}

/**
 * @brief Emits cos(a) into a scalar graph.
 *
 * @param scalar  Scalar graph of the lowering.
 * @param a       Scalar node of the argument.
 * @return        Scalar node of f(a).
 */
template<class Scalar>
Index Cos::scalar(Scalar& scalar, Index a) const {
    // Single scalar operation
    return scalar.make(Scalar::Op::cos, a);
}

/**
 * @brief Numerical value of cos(a).
 *
 * @param x  Argument.
 * @return   f(x).
 */
inline double Cos::value(double x) {
    return std::cos(x);
}

} // namespace fem::tensor_expression
