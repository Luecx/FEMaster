#pragma once
// Definitions of Dot. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Result shape of a full contraction.
 *
 * @param left   Primal shape of the left operand.
 * @param right  Primal shape of the right operand, equal to left.
 * @return       Scalar shape.
 */
constexpr Dimensions Dot::shape(Dimensions left, Dimensions right) {
    // Coefficient-wise pairing requires equal shapes
    if (!(left == right)) throw std::logic_error("dot shape mismatch");
    return {};
}

/**
 * @brief Terms of the full contraction: c = sum_k a_k * b_k.
 *
 * @param left   Primal shape of the left operand.
 * @param right  Primal shape of the right operand (unused, equal to left).
 * @param i      Flat primal result coefficient (always 0).
 * @param visit  Callback visit(j, k, scale) for the term scale * a_j * b_k.
 */
template<class Visit>
constexpr void Dot::terms(const Dimensions& left, const Dimensions& right, Index i, Visit visit) {
    (void) right;
    (void) i;

    // Pair equal flat coefficients
    for (Index k = 0; k < left.size(); ++k) visit(k, k, 1.);
}

/**
 * @brief Reverse rule of a full contraction.
 *
 * c = <a, b>, so dc/da = b and dc/db = a: abar += bar * b, bbar += bar * a,
 * where bar is a scalar that scales the other operand.
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node (scalar).
 */
constexpr void Dot::adjoint(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Operands
    const auto a = graph.child(self, 0);
    const auto b = graph.child(self, 1);

    // The scalar adjoint scales the other operand
    if (adjoints.depends(a)) adjoints.accumulate(a, Hadamard::make(graph, bar, b));
    if (adjoints.depends(b)) adjoints.accumulate(b, Hadamard::make(graph, bar, a));
}

} // namespace fem::tensor_expression
