#pragma once
#include "operation.h"

namespace fem::tensor_expression {

/**
 * @brief Coefficient-wise sum of two tensors of equal shape.
 */
struct Add : Operation {
    constexpr bool operator==(const Add&) const = default;

    // a + b, folding zero operands
    static constexpr NodeId make(Graph& graph, NodeId a, NodeId b);

    // Two linear terms per coefficient
    constexpr Index width() const { return 2; }

    // d(a + b) = da + db
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // Both operands receive the adjoint unchanged
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // c_i = a_i + b_i
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

} // namespace fem::tensor_expression
