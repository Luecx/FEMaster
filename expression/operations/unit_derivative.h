#pragma once
#include "operation.h"

namespace fem::tensor_expression {

/**
 * @brief Derivative of a variable with respect to itself.
 *
 * The node has shape (s, s) for a variable of shape s, flattened as a
 * (size x size) identity. size is the flat size of the variable.
 */
struct UnitDerivative : Operation {
    // Flat size of the differentiated variable
    Index size = 0;

    constexpr bool operator==(const UnitDerivative&) const = default;

    // Insert d(v)/d(v) of the given result shape
    static constexpr NodeId make(Graph& graph, Dimensions shape, Index size);

    // Coefficients are the Kronecker delta of the two flat indices
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

} // namespace fem::tensor_expression
