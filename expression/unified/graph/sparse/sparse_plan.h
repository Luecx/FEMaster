#pragma once
#include "../plan.h"
#include "../kernels.h"
#include <bit>
#include <cstdint>
#include <vector>
#include <type_traits>
#include "component.h"
#include "term.h"
#include "recipe.h"
#include "node_layout.h"

namespace fem::tensor_expression::detail {

template<Index Components,Index Terms>
struct SparsePlan {
    std::array<Component,Components> components{};
    std::array<Recipe,Components> recipes{};
    std::array<Term,Terms> terms{};
    std::array<NodeLayout,max_nodes> layouts{};
    Index slot_count=0,recipe_count=0,term_count=0;
};

} // namespace fem::tensor_expression::detail
