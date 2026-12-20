#pragma once
// Definitions of Reciprocal. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Derivative factor of 1 / a.
 *
 * d (1/a) / da = -1/a^2 = -(1/a) * (1/a), expressed with the node itself.
 *
 * @param graph  Graph that owns the node.
 * @param self   This node f(a).
 * @param a      Argument node.
 * @return       Node id of f'(a).
 */
constexpr NodeId Reciprocal::factor(Graph& graph, NodeId self, NodeId a) const {
    // f'(a) = -(1/a)^2
    (void) a;
    return Negate::make(graph, Hadamard::make(graph, self, self));
}

/**
 * @brief Reverse rule of 1 / a.
 *
 * abar += -(bar * (1/a) * (1/a)). The sign is applied outside of the
 * product, so no separate negated factor node is created.
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node (scalar).
 */
constexpr void Reciprocal::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Argument
    const auto a = graph.child(self, 0);

    // Negated, scaled square of the node
    adjoints.accumulate(a, Negate::make(graph, Hadamard::make(graph, bar, Hadamard::make(graph, self, self))));
}

/**
 * @brief Constant folding of the reciprocal.
 *
 * @param in   Constant argument.
 * @param out  Receives 1 / in[0].
 * @return     true if the argument is nonzero (folded), false otherwise.
 */
constexpr bool Reciprocal::fold(const double* in, double* out) const {
    // A zero argument is left to the numerical evaluation
    if (in[0] == 0.) return false;

    out[0] = 1. / in[0];
    return true;
}

/**
 * @brief Numerical value of 1 / a.
 *
 * @param x  Argument.
 * @return   f(x).
 */
inline double Reciprocal::value(double x) {
    return 1. / x;
}

} // namespace fem::tensor_expression
