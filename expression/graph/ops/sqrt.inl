#pragma once
// Definitions of Sqrt. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Derivative factor of sqrt(a).
 *
 * d sqrt(a) / da = 0.5 * 1 / sqrt(a), expressed with the node itself.
 *
 * @param graph  Graph that owns the node.
 * @param self   This node f(a).
 * @param a      Argument node.
 * @return       Node id of f'(a).
 */
constexpr NodeId Sqrt::factor(Graph& graph, NodeId self, NodeId a) const {
    // f'(a) = 0.5 * 1/sqrt(a)
    (void) a;
    return Hadamard::make(graph, Constant::make(graph, {}, 0.5), Reciprocal::make(graph, self));
}

/**
 * @brief Emits sqrt(a) into a scalar graph.
 *
 * @param scalar  Scalar graph of the lowering.
 * @param a       Scalar node of the argument.
 * @return        Scalar node of f(a).
 */
template<class Scalar>
Index Sqrt::scalar(Scalar& scalar, Index a) const {
    // Single scalar operation
    return scalar.make(Scalar::Op::sqrt, a);
}

/**
 * @brief Numerical value of sqrt(a).
 *
 * @param x  Argument.
 * @return   f(x).
 */
inline double Sqrt::value(double x) {
    return std::sqrt(x);
}

} // namespace fem::tensor_expression
