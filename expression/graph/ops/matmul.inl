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

/**
 * @brief Scalar lowering of a matrix product.
 *
 * A dense primal product is cheaper to execute as a small matrix kernel than
 * as hundreds of individually scheduled scalar sums. In hybrid mode a primal
 * matrix-matrix product is therefore kept as one dense product, provided the
 * sparse plan proves that every demanded coefficient is exactly the full
 * inner product of slots (no structural zeros, no merged terms, no scaling).
 * The full product and the upper triangle (demanded by a symmetric()
 * consumer) are supported. Symmetry of arbitrary inputs is never inferred.
 * Everything else falls back to the ordinary recipes.
 *
 * @param lowering  Scalar lowering state.
 * @param self      This node.
 */
template<class Lowering>
void Matmul::lower(Lowering& lowering, NodeId self) const {
    const auto& plan   = lowering.plan();
    const auto& sparse = lowering.sparse();
    const auto& layout = sparse.layouts[self];

    // Only primal matrix-matrix products in hybrid mode
    const bool candidate = lowering.hybrid() && axes.rank == 0 && left.rank == 2 && right.rank == 2;
    if (candidate) {
        // Product dimensions
        const Index rows  = left.dims[0];
        const Index inner = left.dims[1];
        const Index cols  = right.dims[1];

        // Full product or exactly the upper triangle of a square product
        const bool upper = rows == cols && rows > 1 && layout.recipe_count == rows * (rows + 1) / 2;
        const bool large = rows * inner * cols >= 256 && cols >= 4;

        if ((upper || layout.recipe_count == rows * cols) && large) {
            // Operands and access to the logical coefficients
            const auto a     = plan.graph.child(self, 0);
            const auto b     = plan.graph.child(self, 1);
            const auto entry = [&](NodeId id, Index j) { return sparse.components[plan.offset[id] + j]; };

            // Prove that every recipe is the complete inner product of slots
            bool  dense        = true;
            Index recipe_index = layout.first_recipe;
            for (Index r = 0; r < rows && dense; ++r) {
                for (Index c = upper ? r : 0; c < cols && dense; ++c) {
                    const auto recipe = sparse.recipes[recipe_index++];
                    const auto dst    = entry(self, r * cols + c);

                    // The recipe defines this coefficient, has no constant and n terms
                    dense = !dst.fixed() && dst.slot == recipe.destination
                         && recipe.constant == 0. && recipe.term_count == inner;

                    // Every product a_rk * b_kc is one of its terms with scale one
                    for (Index k = 0; k < inner && dense; ++k) {
                        auto x = entry(a, r * inner + k);
                        auto y = entry(b, k * cols + c);
                        if (x.fixed() || y.fixed()) {
                            dense = false;
                            break;
                        }

                        // Terms store their slots ordered
                        if (x.slot > y.slot) std::swap(x, y);

                        bool found = false;
                        for (Index t = 0; t < recipe.term_count; ++t) {
                            const auto term = sparse.terms[recipe.first_term + t];
                            found |= term.a == x.slot && term.b == y.slot && term.scale == 1.;
                        }
                        dense &= found;
                    }
                }
            }

            if (dense) {
                // Dense operand arrays of the matrix kernel
                typename Lowering::MatrixProduct product{rows, inner, cols, {}, {}, upper};
                for (Index j = 0; j < rows * inner; ++j) product.left.push_back(lowering.component(a, j));
                for (Index j = 0; j < inner * cols; ++j) product.right.push_back(lowering.component(b, j));

                // Result entries become matrix entry nodes of the scalar graph
                const auto values = lowering.graph().matrix_product(std::move(product));
                for (Index j = 0; j < values.size(); ++j)
                    if (values[j] != invalid_node) lowering.assign(entry(self, j).slot, values[j]);
                return;
            }
        }
    }

    // Fallback: ordinary sum-of-products recipes
    lowering.recipes(self);
}

} // namespace fem::tensor_expression
