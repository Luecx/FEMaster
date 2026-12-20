#pragma once
// Definitions of Cross. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Result shape of a cross product.
 *
 * @param left   Primal shape of the left operand, (3).
 * @param right  Primal shape of the right operand, (3).
 * @return       (3).
 */
constexpr Dimensions Cross::shape(Dimensions left, Dimensions right) {
    // Only for 3-vectors
    if (!(left == dimensions<Shape<3>>()) || !(left == right)) throw std::logic_error("cross shape mismatch");
    return left;
}

/**
 * @brief Terms of coefficient i of a cross product.
 *
 * With j = (i + 1) % 3 and k = (i + 2) % 3:  c_i = a_j b_k - a_k b_j.
 *
 * @param left   Primal shape of the left operand (unused).
 * @param right  Primal shape of the right operand (unused).
 * @param i      Flat primal result coefficient in [0, 3).
 * @param visit  Callback visit(j, k, scale) for the term scale * a_j * b_k.
 */
template<class Visit>
constexpr void Cross::terms(const Dimensions& left, const Dimensions& right, Index i, Visit visit) {
    (void) left;
    (void) right;

    // Cyclic successors of i
    const Index j = (i + 1) % 3;
    const Index k = (i + 2) % 3;

    // a_j b_k - a_k b_j
    visit(j, k,  1.);
    visit(k, j, -1.);
}

/**
 * @brief Reverse rule of a cross product.
 *
 * For c = a x b and any w:  <w, a x b> = <b x w, a> = <w x a, b>.
 * Hence abar += b x cbar and bbar += cbar x a.
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node.
 */
constexpr void Cross::adjoint(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Operands
    const auto a = graph.child(self, 0);
    const auto b = graph.child(self, 1);

    // Scalar triple product identities
    adjoints.accumulate(a, Cross::make(graph, b, bar));
    adjoints.accumulate(b, Cross::make(graph, bar, a));
}

} // namespace fem::tensor_expression
