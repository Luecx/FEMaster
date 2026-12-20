#pragma once
#include "operation.h"
#include "../shape.h"
#include <cstdint>

namespace fem::tensor_expression {

// A node stores local information only, never the expression history.
struct GraphNode {
    Operation op = Operation::zero;
    Dimensions shape{};
    Dimensions left{}, right{}, axes{}; // original operands/extra axes of bilinear operations
    Index right_mask = 0;               // derivative axes belonging to the right operand
    Index first_child = 0, child_count = 0;
    Index p = 0, q = 0;                 // local parameters (axis, slice offset, etc.)
    double value = 0.0;
    std::uint64_t dependencies = 0;
};

} // namespace fem::tensor_expression
