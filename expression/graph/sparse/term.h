#pragma once
#include "../plan.h"
#include "../kernels.h"
#include <bit>
#include <cstdint>
#include <vector>
#include <type_traits>

namespace fem::tensor_expression::detail {

struct Term {
    Index a=invalid_node,b=invalid_node; // b absent: linear term
    double scale=0.;
    constexpr bool operator==(const Term&) const=default;
};

} // namespace fem::tensor_expression::detail
