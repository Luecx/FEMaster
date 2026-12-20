#pragma once
#include "operation.h"

namespace fem::tensor_expression {

/**
 * @brief Structural zero tensor.
 *
 * Zero is the first alternative of OperationVariant, so a default constructed
 * node is a zero. All constructors fold zero operands eagerly, and every
 * derivative that does not depend on the variable is a Zero node. This is how
 * structural zeros of derivatives vanish before any code is generated.
 */
struct Zero : Operation {
    constexpr bool operator==(const Zero&) const = default;

    // Insert (or reuse) the zero tensor of a shape
    static constexpr NodeId make(Graph& graph, Dimensions shape);

    // Every coefficient is the known constant 0
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

} // namespace fem::tensor_expression
