#pragma once
#include "operation.h"
#include "common_graph.h"
#include "shape_of.h"
#include "../graph/model/expression.h"

namespace fem::tensor_expression {

/**
 * @brief Common base of all products that are linear in each operand.
 *
 * A bilinear operation c = a o b is described by the primal operand shapes
 * left and right and by a rule that enumerates, for every flat coefficient i
 * of the primal result, the terms scale * a_j * b_k (Derived::terms).
 *
 * Derivatives of products are again products of the same kind, only with
 * derivative axes appended (product rule). Instead of materializing a Jacobian
 * the derivative is the same operation applied to (da, b) and (a, db). The
 * appended axes are recorded in axes, and right_mask marks which of them
 * belong to the right operand (bit i set: axis i is an axis of b, otherwise
 * of a). The result shape is (Derived::shape(left, right), axes).
 *
 * Derived classes provide:
 *  - static shape(left, right)              primal result shape (validates)
 *  - static terms(left, right, i, visit)    visit(j, k, scale) per term
 *  - width()                                number of terms per coefficient
 *  - adjoint(Adjoints&, self, bar)          reverse rule (optional)
 *
 * @tparam Derived  Concrete product (CRTP).
 */
template<class Derived>
struct Bilinear : Operation {
    // Primal operand shapes, without derivative axes
    Dimensions left{};
    Dimensions right{};

    // Appended derivative axes and the bit mask of axes owned by the right operand
    Dimensions axes{};
    Index      right_mask = 0;

    // Position of one derivative coordinate inside both operands. The operand
    // coefficient of primal index j is j * left_stride + left (same for right)
    struct Indices {
        Index left         = 0;
        Index right        = 0;
        Index left_stride  = 1;
        Index right_stride = 1;
    };

    constexpr bool operator==(const Bilinear&) const = default;

    // Typed frontend: product of two expressions with a static result shape
    template<Expr A, Expr B>
    static constexpr auto expression(A a, B b);

    // Primal product of a and b (no derivative axes)
    static constexpr NodeId make(Graph& graph, NodeId a, NodeId b);

    // General product, used by the product rule of derivatives
    static constexpr NodeId make(Graph& graph, NodeId a, NodeId b, Dimensions left, Dimensions right,
                                 Dimensions axes = {}, Index right_mask = 0);

    // Product rule: d(a o b) = da o b + a o db
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // Rejects derivative contractions, then dispatches to Derived::adjoint
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // Default reverse rule of a primal product: none
    constexpr void adjoint(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // Operand offsets/strides of derivative coordinate d
    constexpr Indices indices(Index derivative) const;

    // One local sum of products per coefficient and derivative coordinate
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

} // namespace fem::tensor_expression
