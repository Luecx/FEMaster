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

} // namespace fem::tensor_expression
