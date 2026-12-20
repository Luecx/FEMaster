#pragma once
#include "../shape.h"

namespace fem::tensor_expression {

// Compile-time construction limits, not kernel memory allocations.
#ifndef FEM_EXPRESSION_MAX_NODES
#define FEM_EXPRESSION_MAX_NODES 2048
#endif
inline constexpr Index max_nodes = FEM_EXPRESSION_MAX_NODES;
inline constexpr Index max_edges = 4*max_nodes;
inline constexpr Index max_inputs = 64;
inline constexpr Index max_outputs = 64;

} // namespace fem::tensor_expression
