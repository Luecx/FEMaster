#pragma once
#include "../plan.h"
#include "../kernels.h"
#include <bit>
#include <cstdint>
#include <vector>
#include <type_traits>

namespace fem::tensor_expression::detail {

constexpr bool special(Operation op) {
    return op==Operation::inverse || op==Operation::determinant ||
           op==Operation::reciprocal || op==Operation::sin || op==Operation::cos ||
           op==Operation::exp || op==Operation::sqrt || op==Operation::sinc2 || op==Operation::cosc2;
}

} // namespace fem::tensor_expression::detail
