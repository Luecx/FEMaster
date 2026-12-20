#pragma once
// Definitions of Hadamard. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Result shape of a coefficient-wise product.
 *
 * @param left   Primal shape of the left operand.
 * @param right  Primal shape of the right operand.
 * @return       The shape of the non-scalar operand (or scalar for two scalars).
 */
constexpr Dimensions Hadamard::shape(Dimensions left, Dimensions right) {
    // Two tensors must agree, a scalar broadcasts
    if (left.rank && right.rank && !(left == right)) throw std::logic_error("hadamard shape mismatch");
    return left.rank ? left : right;
}

/**
 * @brief Terms of coefficient i of a coefficient-wise product.
 *
 * c_i = a_i * b_i, where a scalar operand always contributes coefficient 0.
 *
 * @param left   Primal shape of the left operand.
 * @param right  Primal shape of the right operand.
 * @param i      Flat primal result coefficient.
 * @param visit  Callback visit(j, k, scale) for the term scale * a_j * b_k.
 */
template<class Visit>
constexpr void Hadamard::terms(const Dimensions& left, const Dimensions& right, Index i, Visit visit) {
    // Single product, scalars broadcast
    visit(left.rank ? i : 0, right.rank ? i : 0, 1.);
}

/**
 * @brief Reverse rule of a coefficient-wise product.
 *
 * For equal shapes: abar += bar * b and bbar += bar * a (coefficient-wise).
 * If a is a scalar that scales a tensor b, every coefficient of c depends on
 * a, hence abar += <bar, b> (dot product). Symmetric for a scalar b.
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node.
 */
constexpr void Hadamard::adjoint(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Operands and their ranks
    const auto a  = graph.child(self, 0);
    const auto b  = graph.child(self, 1);
    const auto as = graph.node(a).shape;
    const auto bs = graph.node(b).shape;

    // Scalar operand scaling a tensor: the adjoint is a contraction
    if (adjoints.depends(a))
        adjoints.accumulate(a, as.rank == 0 && bs.rank != 0 ? Dot::make(graph, bar, b) : Hadamard::make(graph, bar, b));
    if (adjoints.depends(b))
        adjoints.accumulate(b, bs.rank == 0 && as.rank != 0 ? Dot::make(graph, bar, a) : Hadamard::make(graph, bar, a));
}

} // namespace fem::tensor_expression
