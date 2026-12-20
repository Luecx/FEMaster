#pragma once
// Definitions of Determinant. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts the determinant of a 3 x 3 matrix.
 *
 * @param graph  Graph to insert into.
 * @param a      Matrix operand of shape (3, 3).
 * @return       Node id of det(a).
 */
constexpr NodeId Determinant::make(Graph& graph, NodeId a) {
    // Only 3 x 3 matrices
    if (!(graph.node(a).shape == dimensions<Shape<3, 3>>())) throw std::logic_error("determinant requires a 3x3 matrix");

    return graph.insert(Determinant{}, Dimensions{}, {a});
}

/**
 * @brief Forward derivative of the determinant.
 *
 * Jacobi's formula: d(det A) = tr(adj(A) dA) = <cof(A), dA>. The cofactor
 * matrix is the bilinear form cof(A, A), the contraction with dA is a Dot
 * whose derivative axes all belong to dA.
 *
 * @param graph     Graph that owns the node.
 * @param self      This node.
 * @param variable  Differentiation variable.
 * @return          Node id of the derivative.
 */
constexpr NodeId Determinant::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    // Matrix, its shape and the variable shape
    const auto a  = graph.child(self, 0);
    const auto s  = graph.node(a).shape;
    const auto vs = graph.node(variable).shape;

    // cof(A)
    const auto cof = Cofactor::make(graph, a, a);

    // <cof(A), dA>, all derivative axes on the right
    return Dot::make(graph, cof, graph.differentiate(a, variable), s, s, vs, (Index{1} << vs.rank) - 1);
}

/**
 * @brief Reverse rule of the determinant: Abar += bar * cof(A).
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node (scalar).
 */
constexpr void Determinant::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Matrix operand
    const auto a = graph.child(self, 0);

    // Scaled cofactor matrix
    adjoints.accumulate(a, Hadamard::make(graph, bar, Cofactor::make(graph, a, a)));
}

/**
 * @brief Constant folding of the determinant.
 *
 * @param in   Constant 3 x 3 matrix.
 * @param out  Receives det(in).
 * @return     Always true.
 */
constexpr bool Determinant::fold(const double* in, double* out) const {
    // Polynomial, always representable
    out[0] = value(in, Cofactor::evaluate(in));
    return true;
}

/**
 * @brief Emits the determinant into a scalar graph.
 *
 * @param scalar  Scalar graph of the lowering.
 * @param in      Scalar nodes of the 9 matrix coefficients.
 * @param out     Receives the scalar node of det(A).
 */
template<class Scalar>
void Determinant::lower_scalar(Scalar& scalar, const Index* in, Index* out) const {
    // Cofactors are a by-product
    std::array<Index, 9> c{};
    out[0] = Determinant::scalar(scalar, in, c);
}

/**
 * @brief Numerical determinant.
 *
 * @param in   Flat 3 x 3 matrix.
 * @param out  Receives det(in).
 */
#if defined(__GNUC__) || defined(__clang__)
[[gnu::always_inline]]
#endif
inline void Determinant::evaluate(const double* in, double* out) const {
    // Expansion along the first row
    out[0] = value(in, Cofactor::evaluate(in));
}

/**
 * @brief Determinant from precomputed cofactors.
 *
 * Expansion along the first row: det(A) = sum_j a_(0, j) cof_(0, j).
 *
 * @param a  Flat 3 x 3 matrix.
 * @param c  Its cofactor matrix.
 * @return   det(a).
 */
constexpr double Determinant::value(const double* a, const std::array<double, 9>& c) {
    return a[0] * c[0] + a[1] * c[1] + a[2] * c[2];
}

/**
 * @brief Emits cofactors and determinant of a 3 x 3 matrix into a scalar graph.
 *
 * Each cofactor is the 2 x 2 minor of the cyclically following rows (r1, r2)
 * and columns (k1, k2): c_(r, k) = a_(r1, k1) a_(r2, k2) - a_(r1, k2) a_(r2, k1).
 * The determinant is the expansion along the first row. Shared by Inverse.
 *
 * @param scalar  Scalar graph of the lowering.
 * @param a       Scalar nodes of the 9 matrix coefficients.
 * @param c       Receives the scalar nodes of the 9 cofactors.
 * @return        Scalar node of det(A).
 */
template<class Scalar>
Index Determinant::scalar(Scalar& scalar, const Index* a, std::array<Index, 9>& c) {
    // 2 x 2 minors
    for (Index j = 0; j < 9; ++j) {
        // Entry (r, k) and its cyclically following rows/columns
        const Index r  = j / 3;
        const Index k  = j % 3;
        const Index r1 = 3 * ((r + 1) % 3);
        const Index r2 = 3 * ((r + 2) % 3);
        const Index k1 = (k + 1) % 3;
        const Index k2 = (k + 2) % 3;

        c[j] = scalar.add(scalar.mul(a[r1 + k1], a[r2 + k2]),
                          scalar.negate(scalar.mul(a[r1 + k2], a[r2 + k1])));
    }

    // Expansion along the first row
    return scalar.add(scalar.add(scalar.mul(a[0], c[0]), scalar.mul(a[1], c[1])), scalar.mul(a[2], c[2]));
}

} // namespace fem::tensor_expression
