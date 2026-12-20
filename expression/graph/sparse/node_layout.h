#pragma once
#include "../plan.h"
#include "../kernels.h"
#include <bit>
#include <cstdint>
#include <vector>
#include <type_traits>

namespace fem::tensor_expression::detail {

struct NodeLayout {
    Index first_recipe=0,recipe_count=0;
    Index special_offset=invalid_node;
};

} // namespace fem::tensor_expression::detail
