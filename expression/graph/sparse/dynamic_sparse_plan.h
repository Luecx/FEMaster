#pragma once
#include "../plan.h"
#include "../kernels.h"
#include <bit>
#include <cstdint>
#include <vector>
#include <type_traits>
#include "sparse_plan.h"

namespace fem::tensor_expression::detail {

// Heap-backed storage for the offline source generator. The existing
// constexpr evaluator retains exactly the same fixed-size storage.
struct DynamicSparsePlan {
    std::vector<Component> components;
    std::vector<Recipe> recipes;
    std::vector<Term> terms;
    std::array<NodeLayout,max_nodes> layouts{};
    Index slot_count=0,recipe_count=0,term_count=0;
};

} // namespace fem::tensor_expression::detail
