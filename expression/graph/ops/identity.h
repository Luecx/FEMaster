#pragma once
#include "operation.h"

namespace fem::tensor_expression {

/**
 * @brief Square identity matrix.
 */
struct Identity : Operation {
    constexpr bool operator==(const Identity&) const = default;

    // Insert the n x n identity
    static constexpr NodeId make(Graph& graph, Index n);

    // Coefficients are the Kronecker delta of row and column
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

} // namespace fem::tensor_expression
