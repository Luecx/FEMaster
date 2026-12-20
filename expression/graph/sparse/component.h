#pragma once
#include "../plan.h"
#include "../kernels.h"
#include <bit>
#include <cstdint>
#include <vector>
#include <type_traits>

namespace fem::tensor_expression::detail {

// A logical component is either a known constant or the index of a numerical
// value. Equal indices prove equal coefficients, including across copies.
struct Component {
    Index slot=invalid_node;
    double constant=0.;
    constexpr bool fixed() const { return slot==invalid_node; }
};

} // namespace fem::tensor_expression::detail
