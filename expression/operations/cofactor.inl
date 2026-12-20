#pragma once
// Definitions of Cofactor. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Result shape of the cofactor matrix.
 *
 * @param left   Primal shape of the left operand, (3, 3).
 * @param right  Primal shape of the right operand, (3, 3).
 * @return       (3, 3).
 */
constexpr Dimensions Cofactor::shape(Dimensions left, Dimensions right) {
    // Only for 3 x 3 matrices
    if (!(left == dimensions<Shape<3, 3>>()) || !(left == right)) throw std::logic_error("cofactor shape mismatch");
    return left;
}

/**
 * @brief Terms of coefficient i of the cofactor matrix.
 *
 * For entry (row, col) let r1, r2 be the cyclically following rows and c1, c2
 * the cyclically following columns. Then
 *
 *     cof_(row, col) = a_(r1, c1) b_(r2, c2) - a_(r1, c2) b_(r2, c1)
 *
 * The cyclic order makes the sign (-1)^(row + col) implicit.
 *
 * @param left   Primal shape of the left operand (unused).
 * @param right  Primal shape of the right operand (unused).
 * @param i      Flat primal result coefficient in [0, 9).
 * @param visit  Callback visit(j, k, scale) for the term scale * a_j * b_k.
 */
template<class Visit>
constexpr void Cofactor::terms(const Dimensions& left, const Dimensions& right, Index i, Visit visit) {
    (void) left;
    (void) right;

    // Entry and flat offsets of the following rows
    const Index row = i / 3;
    const Index col = i % 3;
    const Index j   = 3 * ((row + 1) % 3);
    const Index k   = 3 * ((row + 2) % 3);

    // Following columns
    const Index c1 = (col + 1) % 3;
    const Index c2 = (col + 2) % 3;

    // 2 x 2 minor
    visit(j + c1, k + c2,  1.);
    visit(j + c2, k + c1, -1.);
}

/**
 * @brief Numerical cofactor matrix of a 3 x 3 matrix.
 *
 * Evaluates the terms above with both operands equal to a. Used for constant
 * folding in the sparse builder and by the Kernel for inverse/determinant.
 *
 * @param a  Flat row-major 3 x 3 matrix.
 * @return   Flat row-major cofactor matrix.
 */
#if defined(__GNUC__) || defined(__clang__)
[[gnu::always_inline]]
#endif
constexpr std::array<double, 9> Cofactor::evaluate(const double* a) {
    const auto shape = dimensions<Shape<3, 3>>();

    // Sum of the two products of every coefficient
    std::array<double, 9> c{};
    for (Index i = 0; i < 9; ++i)
        terms(shape, shape, i, [&](Index j, Index k, double scale) { c[i] += scale * a[j] * a[k]; });
    return c;
}

} // namespace fem::tensor_expression
