#pragma once
// Definitions of Sin. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Derivative factor of sin(a).
 *
 * d sin(a) / da = cos(a).
 *
 * @param graph  Graph that owns the node.
 * @param self   This node f(a).
 * @param a      Argument node.
 * @return       Node id of f'(a).
 */
constexpr NodeId Sin::factor(Graph& graph, NodeId self, NodeId a) const {
    (void) self;

    // f'(a) = cos(a)
    return Cos::make(graph, a);
}

/**
 * @brief Numerical value of sin(a).
 *
 * @param x  Argument.
 * @return   f(x).
 */
inline double Sin::value(double x) {
    return std::sin(x);
}

} // namespace fem::tensor_expression
