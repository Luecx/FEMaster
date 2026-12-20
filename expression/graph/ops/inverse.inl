#pragma once
// Definitions of Inverse. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts the inverse of a 3 x 3 matrix.
 *
 * @param graph  Graph to insert into.
 * @param a      Matrix operand of shape (3, 3).
 * @return       Node id of a^-1.
 */
constexpr NodeId Inverse::make(Graph& graph, NodeId a) {
    // Only 3 x 3 matrices
    const auto shape = dimensions<Shape<3, 3>>();
    if (!(graph.node(a).shape == shape)) throw std::logic_error("inverse requires a 3x3 matrix");

    return graph.insert(Inverse{}, shape, {a});
}

/**
 * @brief Forward derivative of the inverse.
 *
 * Differentiating A A^-1 = I gives d(A^-1) = -A^-1 dA A^-1. With derivative
 * axes appended to dA this is computed as two products:
 *
 *     L = A^-1 dA     (derivative axes on the right operand)
 *     d = -(L A^-1)   (derivative axes on the left operand L)
 *
 * @param graph     Graph that owns the node.
 * @param self      This node A^-1.
 * @param variable  Differentiation variable.
 * @return          Node id of the derivative.
 */
constexpr NodeId Inverse::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    // Matrix shape and variable shape
    const auto s  = graph.node(self).shape;
    const auto vs = graph.node(variable).shape;

    // All derivative axes belong to dA
    const Index right = (Index{1} << vs.rank) - 1;

    // L = A^-1 dA
    const auto left = Matmul::make(graph, self, graph.differentiate(graph.child(self, 0), variable), s, s, vs, right);

    // -(L A^-1), the derivative axes now sit on the left operand
    return Negate::make(graph, Matmul::make(graph, left, self, s, s, vs, 0));
}

/**
 * @brief Reverse rule of the inverse.
 *
 * From d(A^-1) = -A^-1 dA A^-1:  <Bbar, d(A^-1)> = <-A^-T Bbar A^-T, dA>,
 * so Abar += -(A^-T Bbar A^-T).
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node A^-1.
 * @param bar       Adjoint of this node.
 */
constexpr void Inverse::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Matrix operand
    const auto a = graph.child(self, 0);

    // -(A^-T Bbar A^-T)
    const auto product = Matmul::make(graph, Matmul::make(graph, SwapAxes::transpose(graph, self), bar),
                                      SwapAxes::transpose(graph, self));
    adjoints.accumulate(a, Negate::make(graph, product));
}

/**
 * @brief Constant folding of the inverse.
 *
 * (A^-1)_(i, j) = cof(A)_(j, i) / det(A). Singular constant matrices are not
 * folded, they are left to the numerical evaluation.
 *
 * @param in   Constant 3 x 3 matrix.
 * @param out  Receives the inverse.
 * @return     true if the matrix is regular (folded), false otherwise.
 */
constexpr bool Inverse::fold(const double* in, double* out) const {
    // Cofactors and determinant
    const auto   c   = Cofactor::evaluate(in);
    const double det = Determinant::value(in, c);
    if (det == 0.) return false;

    // Transposed cofactors over the determinant
    for (Index i = 0; i < 3; ++i)
        for (Index j = 0; j < 3; ++j) out[3 * i + j] = c[3 * j + i] / det;
    return true;
}

/**
 * @brief Emits the inverse into a scalar graph.
 *
 * One division 1 / det(A), then nine products with the transposed cofactors.
 *
 * @param scalar  Scalar graph of the lowering.
 * @param in      Scalar nodes of the 9 matrix coefficients.
 * @param out     Receives the scalar nodes of the 9 inverse coefficients.
 */
template<class Scalar>
void Inverse::lower_scalar(Scalar& scalar, const Index* in, Index* out) const {
    // Cofactors and determinant
    std::array<Index, 9> c{};
    const auto det = Determinant::scalar(scalar, in, c);

    // Inverse determinant, shared by all coefficients
    const auto inv = scalar.div(scalar.constant(1.), det);

    // (A^-1)_(i, j) = c_(j, i) / det
    for (Index j = 0; j < 9; ++j) out[j] = scalar.mul(c[(j % 3) * 3 + j / 3], inv);
}

/**
 * @brief Numerical inverse.
 *
 * @param in   Flat 3 x 3 matrix.
 * @param out  Receives the flat inverse.
 */
#if defined(__GNUC__) || defined(__clang__)
[[gnu::always_inline]]
#endif
inline void Inverse::evaluate(const double* in, double* out) const {
    // Cofactors and inverse determinant
    const auto   c       = Cofactor::evaluate(in);
    const double inv_det = 1. / Determinant::value(in, c);

    // (A^-1)_(i, j) = c_(j, i) / det
    for (Index j = 0; j < 9; ++j) out[j] = c[(j % 3) * 3 + j / 3] * inv_det;
}

} // namespace fem::tensor_expression
