#pragma once
// Definitions of Outer. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Result shape of an outer product.
 *
 * @param left   Primal shape of the left operand.
 * @param right  Primal shape of the right operand.
 * @return       Both shapes appended.
 */
constexpr Dimensions Outer::shape(Dimensions left, Dimensions right) {
    // Every pair of coefficients
    return append(left, right);
}

/**
 * @brief Terms of coefficient i of an outer product.
 *
 * Row-major layout of (shape(a), shape(b)): coefficient i pairs a_(i / size(b))
 * with b_(i % size(b)).
 *
 * @param left   Primal shape of the left operand (unused).
 * @param right  Primal shape of the right operand.
 * @param i      Flat primal result coefficient.
 * @param visit  Callback visit(j, k, scale) for the term scale * a_j * b_k.
 */
template<class Visit>
constexpr void Outer::terms(const Dimensions& left, const Dimensions& right, Index i, Visit visit) {
    (void) left;

    // Single product
    visit(i / right.size(), i % right.size(), 1.);
}

} // namespace fem::tensor_expression
