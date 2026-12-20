#pragma once
#include "operation.h"

namespace fem::tensor_expression {

/**
 * @brief Tensor with all coefficients equal to one constant value.
 *
 * A zero value is always represented by Zero, never by Constant.
 */
struct Constant : Operation {
    // Value of every coefficient
    double value = 0.;

    constexpr bool operator==(const Constant&) const = default;

    // Insert a constant tensor; value zero gives a Zero node
    static constexpr NodeId make(Graph& graph, Dimensions shape, double value);

    // Every coefficient is the known constant value
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

} // namespace fem::tensor_expression
