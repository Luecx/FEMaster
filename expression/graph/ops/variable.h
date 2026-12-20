#pragma once
#include "operation.h"

namespace fem::tensor_expression {

/**
 * @brief Input tensor of the graph.
 *
 * Variables are created by Graph::variable / Graph::internal, because the
 * graph owns the input list. index is the position in that list, which is
 * also the bit of the variable in the dependency mask of every node.
 */
struct Variable : Operation {
    // Position in the input list (and dependency bit)
    Index index = 0;

    // Element-local unknown (marked for inspection only, otherwise identical)
    bool internal = false;

    constexpr bool operator==(const Variable&) const = default;

    // Every coefficient is a numerical value slot that the caller binds
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

} // namespace fem::tensor_expression
