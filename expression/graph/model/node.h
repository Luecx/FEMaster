#pragma once
#include "../../operations/ops.h"
#include "../shape.h"
#include <cstdint>
#include <utility>
#include <variant>

namespace fem::tensor_expression {

/**
 * @brief One node of a tensor graph.
 *
 * A node stores local information only, never the expression history: the
 * operation (with its parameters), the result shape, the range of its operand
 * edges and the set of variables it depends on.
 */
struct GraphNode {
    // Operation and its parameters (Zero by default)
    OperationVariant op{};

    // Cached op.index(). The structural CSE compares every new node with all
    // existing nodes; a plain integer keeps this scan cheap in constant
    // evaluation, where each call into std::variant is expensive
    Index kind = 0;

    // Result shape
    Dimensions shape{};

    // Operand edges [first_child, first_child + child_count) in GraphData::edges
    Index first_child = 0;
    Index child_count = 0;

    // Bit i set: the node depends on variable i
    std::uint64_t dependencies = 0;

    // Calls f with the concrete operation object.
    //
    // f receives a local copy of the operation (at most a few hundred bytes).
    // Inside a std::variant the operation sits deep in a nested union; in
    // constant evaluation every member access through that path is expensive,
    // and the hooks read their parameters in their innermost loops
    template<class F>
    constexpr decltype(auto) visit(F&& f) const {
        return std::visit([&](const auto& stored) -> decltype(auto) {
            const auto local = stored;
            return f(local);
        }, op);
    }
};

} // namespace fem::tensor_expression
