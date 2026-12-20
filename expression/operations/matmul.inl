#pragma once
// Definitions of Matmul. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Result shape of a matrix product.
 *
 * @param left   Primal shape of the left operand, (m, n).
 * @param right  Primal shape of the right operand, (n) or (n, p).
 * @return       (m) or (m, p).
 */
constexpr Dimensions Matmul::shape(Dimensions left, Dimensions right) {
    // Left is a matrix, right a vector or matrix with matching inner dimension
    if (left.rank != 2 || (right.rank != 1 && right.rank != 2) || left.dims[1] != right.dims[0])
        throw std::logic_error("matmul shape mismatch");

    // Rows of a, columns of b (if any)
    auto result = vector_shape(left.dims[0]);
    if (right.rank == 2) result.push(right.dims[1]);
    return result;
}

/**
 * @brief Terms of coefficient i of a matrix product.
 *
 * With n = inner dimension and p = size(right) / n columns (1 for a vector):
 * c_i = c_(r, c) with r = i / p, c = i % p, and
 *
 *     c_(r, c) = sum_k a_(r, k) * b_(k, c)
 *
 * @param left   Primal shape of the left operand.
 * @param right  Primal shape of the right operand.
 * @param i      Flat primal result coefficient.
 * @param visit  Callback visit(j, k, scale) for the term scale * a_j * b_k.
 */
template<class Visit>
constexpr void Matmul::terms(const Dimensions& left, const Dimensions& right, Index i, Visit visit) {
    // Inner dimension and number of columns of b
    const Index inner = left.dims[1];
    const Index cols  = right.size() / inner;

    // Row of a times column of b
    for (Index k = 0; k < inner; ++k) visit((i / cols) * inner + k, k * cols + i % cols, 1.);
}

/**
 * @brief Reverse rule of a matrix product.
 *
 * For C = A B:  Abar += Cbar B^T  and  Bbar += A^T Cbar.
 * For a vector b (c = A b) the first term is the outer product cbar b^T.
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node.
 */
constexpr void Matmul::adjoint(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Operands
    const auto a = graph.child(self, 0);
    const auto b = graph.child(self, 1);

    // Abar += Cbar B^T (outer product for a vector b)
    if (adjoints.depends(a)) {
        if (graph.node(b).shape.rank == 1) adjoints.accumulate(a, Outer::make(graph, bar, b));
        else                               adjoints.accumulate(a, Matmul::make(graph, bar, SwapAxes::transpose(graph, b)));
    }

    // Bbar += A^T Cbar
    if (adjoints.depends(b)) adjoints.accumulate(b, Matmul::make(graph, SwapAxes::transpose(graph, a), bar));
}

} // namespace fem::tensor_expression
