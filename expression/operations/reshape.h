#pragma once
#include "operation.h"
#include "../graph/model/expression.h"

namespace fem::tensor_expression {

/**
 * @brief Reinterpretation of a tensor with a new shape of equal size.
 *
 * Tensors are stored row-major and flat, so a reshape never moves data.
 */
struct Reshape : Operation {
    constexpr bool operator==(const Reshape&) const = default;

    // a viewed with another shape; no-op for an equal shape
    static constexpr NodeId make(Graph& graph, NodeId a, Dimensions shape);

    // d(reshape(a)) = reshape(da) with the derivative axes appended
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // abar += reshape(bar) back to the operand shape
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // c_i = a_i
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

// Frontend: a viewed with shape S (same number of coefficients)
template<class S, Expr A>
constexpr auto reshape(A a) {
    static_assert(S::size == A::size);
    return Expression<S>{a.graph, Reshape::make(*a.graph, a.id, dimensions<S>())};
}

} // namespace fem::tensor_expression
