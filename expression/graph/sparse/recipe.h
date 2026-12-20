#pragma once
#include "../plan.h"
#include "../kernels.h"
#include <bit>
#include <cstdint>
#include <vector>
#include <type_traits>

namespace fem::tensor_expression::detail {

struct Recipe {
    Index destination=0,first_term=0,term_count=0;
    double constant=0.;
};

} // namespace fem::tensor_expression::detail
