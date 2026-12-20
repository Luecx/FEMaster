#pragma once
// Definitions of Exp. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Derivative factor of exp(a).
 *
 * d exp(a) / da = exp(a), i.e. the node itself.
 *
 * @param graph  Graph that owns the node.
 * @param self   This node f(a).
 * @param a      Argument node.
 * @return       Node id of f'(a).
 */
constexpr NodeId Exp::factor(Graph& graph, NodeId self, NodeId a) const {
    // f'(a) = the node itself
    (void) graph;
    (void) a;
    return self;
}

/**
 * @brief Emits exp(a) into a scalar graph.
 *
 * @param scalar  Scalar graph of the lowering.
 * @param a       Scalar node of the argument.
 * @return        Scalar node of f(a).
 */
template<class Scalar>
Index Exp::scalar(Scalar& scalar, Index a) const {
    // Single scalar operation
    return scalar.make(Scalar::Op::exp, a);
}

/**
 * @brief Numerical value of exp(a).
 *
 * @param x  Argument.
 * @return   f(x).
 */
inline double Exp::value(double x) {
    return std::exp(x);
}

} // namespace fem::tensor_expression
