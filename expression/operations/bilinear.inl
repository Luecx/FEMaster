#pragma once
// Definitions of Bilinear. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Typed frontend of a product.
 *
 * The result shape is computed at compile time by Derived::shape, so shape
 * errors are compile errors of the calling expression.
 *
 * @param a  Left operand.
 * @param b  Right operand.
 * @return   Expression of a o b.
 */
template<class Derived>
template<Expr A, Expr B>
constexpr auto Bilinear<Derived>::expression(A a, B b) {
    // Static result shape (validated by the product)
    constexpr auto shape = Derived::shape(dimensions<typename A::shape>(), dimensions<typename B::shape>());

    // Node of the common graph
    auto& graph = common_graph(a, b);
    return Expression<ShapeOf<shape>>{&graph, Derived::make(graph, a.id, b.id)};
}

/**
 * @brief Inserts the primal product of two tensors.
 *
 * @param graph  Graph to insert into.
 * @param a      Left operand.
 * @param b      Right operand.
 * @return       Node id of a o b.
 */
template<class Derived>
constexpr NodeId Bilinear<Derived>::make(Graph& graph, NodeId a, NodeId b) {
    // Operand shapes are the primal shapes, there are no derivative axes
    return make(graph, a, b, graph.node(a).shape, graph.node(b).shape);
}

/**
 * @brief Inserts a product, possibly with appended derivative axes.
 *
 * The operand a has shape (left, axes owned by a), b has shape (right, axes
 * owned by b), in the order of axes. The result has shape
 * (Derived::shape(left, right), axes).
 *
 * @param graph       Graph to insert into.
 * @param a           Left operand (or its derivative).
 * @param b           Right operand (or its derivative).
 * @param left        Primal shape of the left operand.
 * @param right       Primal shape of the right operand.
 * @param axes        Appended derivative axes.
 * @param right_mask  Bit i set: axis i belongs to the right operand.
 * @return            Node id of the product.
 */
template<class Derived>
constexpr NodeId Bilinear<Derived>::make(Graph& graph, NodeId a, NodeId b, Dimensions left, Dimensions right,
                                         Dimensions axes, Index right_mask) {
    // Primal result shape (validated by the product) with derivative axes
    const auto shape = append(Derived::shape(left, right), axes);

    // A product with a zero factor is zero
    if (graph.is_zero(a) || graph.is_zero(b)) return Zero::make(graph, shape);

    // Expected operand shapes: primal shape plus the owned derivative axes
    Dimensions la = left;
    Dimensions ra = right;
    for (Index i = 0; i < axes.rank; ++i) {
        if (right_mask & (Index{1} << i)) ra.push(axes.dims[i]);
        else                              la.push(axes.dims[i]);
    }
    if (!(graph.node(a).shape == la) || !(graph.node(b).shape == ra))
        throw std::logic_error("bilinear derivative shape mismatch");

    // Parameters of the node
    Derived op{};
    op.left       = left;
    op.right      = right;
    op.axes       = axes;
    op.right_mask = right_mask;
    return graph.insert(op, shape, {a, b});
}

/**
 * @brief Forward derivative of a product (product rule).
 *
 * d(a o b)/dv = (da/dv) o b + a o (db/dv)
 *
 * Both terms are the same product with the variable axes appended. In the
 * first term the new axes belong to the left operand (mask unchanged), in the
 * second term to the right operand (new bits set). Higher derivatives simply
 * append further axes. Independent terms are zero and vanish in make.
 *
 * @param graph     Graph that owns the node.
 * @param self      This node.
 * @param variable  Differentiation variable.
 * @return          Node id of the derivative.
 */
template<class Derived>
constexpr NodeId Bilinear<Derived>::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    // Operands
    const auto a = graph.child(self, 0);
    const auto b = graph.child(self, 1);

    // Existing derivative axes followed by the variable axes
    const auto vs       = graph.node(variable).shape;
    const auto extended = append(axes, vs);

    // In the second term the new axes belong to the right operand
    Index mask = right_mask;
    for (Index i = axes.rank; i < extended.rank; ++i) mask |= Index{1} << i;

    // da o b + a o db
    return Add::make(graph,
                     Derived::make(graph, graph.differentiate(a, variable), b, left, right, extended, right_mask),
                     Derived::make(graph, a, graph.differentiate(b, variable), left, right, extended, mask));
}

/**
 * @brief Reverse rule entry of a product.
 *
 * Reverse rules are only defined for primal products. Pulling back through a
 * product that already carries derivative axes is not supported.
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node.
 * @param bar       Adjoint of this node.
 */
template<class Derived>
constexpr void Bilinear<Derived>::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    // Only primal products
    if (axes.rank) throw std::logic_error("pullback of derivative contraction not implemented");

    // Product specific rule
    static_cast<const Derived&>(*this).adjoint(adjoints, self, bar);
}

/**
 * @brief Default reverse rule of a product: reports a missing rule.
 *
 * @param adjoints  Reverse pass state (unused).
 * @param self      This node.
 * @param bar       Adjoint of this node (unused).
 */
template<class Derived>
constexpr void Bilinear<Derived>::adjoint(Adjoints& adjoints, NodeId self, NodeId bar) const {
    (void) adjoints;
    (void) bar;

    // Products without a rule (outer, cofactor) end up here
    if (self != invalid_node) throw std::logic_error("missing tensor pullback rule");
}

/**
 * @brief Decodes a flat derivative coordinate into operand offsets.
 *
 * The derivative coordinate d enumerates all appended axes in row-major
 * order. Each axis belongs to either operand. Walking the axes from the last
 * to the first gives, per operand, the flat offset of the coordinate inside
 * its own derivative axes and the stride of one primal coefficient.
 *
 * @param derivative  Flat derivative coordinate in [0, size(axes)).
 * @return            Offsets and strides in both operands.
 */
template<class Derived>
constexpr typename Bilinear<Derived>::Indices Bilinear<Derived>::indices(Index derivative) const {
    Indices result;
    for (Index i = axes.rank; i-- > 0;) {
        // Coordinate along axis i
        const Index coordinate = derivative % axes.dims[i];
        derivative            /= axes.dims[i];

        // Accumulate into the operand that owns the axis
        if (right_mask & (Index{1} << i)) {
            result.right        += coordinate * result.right_stride;
            result.right_stride *= axes.dims[i];
        } else {
            result.left        += coordinate * result.left_stride;
            result.left_stride *= axes.dims[i];
        }
    }
    return result;
}

/**
 * @brief Coefficient structure of a product.
 *
 * The result is laid out as (primal coefficient i, derivative coordinate d)
 * with d fastest. For every pair the product rule of Derived enumerates the
 * terms scale * a_j * b_k of the primal coefficient i. With derivative axes,
 * the operand coefficients are shifted to the derivative coordinate d. The
 * local sum drops structural zeros and merges equal slot pairs.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Derived>
template<class Builder>
constexpr void Bilinear<Derived>::sparse(Builder& builder, NodeId self) const {
    const auto& graph = builder.graph();

    // Operand and result coefficients
    const auto* a   = builder.components(graph.child(self, 0));
    const auto* b   = builder.components(graph.child(self, 1));
    auto*       dst = builder.components(self);

    // Number of derivative coordinates and of primal coefficients
    const Index count = axes.size();
    const Index base  = builder.size(self) / count;

    // Decode each derivative coordinate once for all primal coefficients
    for (Index d = 0; d < count; ++d) {
        const auto ix = indices(d);
        for (Index i = 0; i < base; ++i) {
            // Sum of products of primal coefficient i at coordinate d
            typename Builder::Sum sum;
            Derived::terms(left, right, i, [&](Index j, Index k, double scale) {
                sum.add(a[j * ix.left_stride + ix.left], b[k * ix.right_stride + ix.right], scale);
            });
            dst[i * count + d] = builder.materialize(sum);
        }
    }
}

} // namespace fem::tensor_expression
