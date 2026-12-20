#pragma once
#include "../../../expression.h"

namespace unified_shell::complete {
using namespace fem::tensor_expression;

// Four-node bilinear shape functions and their parametric derivatives.
inline constexpr auto shape_kernel=[](Graph& g) {
    auto r=g.variable<>(),s=g.variable<>();
    return outputs(
        0.25*stack((1-r)*(1-s),(1+r)*(1-s),(1+r)*(1+s),(1-r)*(1+s)),
        0.25*stack(-(1-s),(1-s),(1+s),-(1+s)),
        0.25*stack(-(1-r),-(1+r),(1+r),(1-r)));
};
}
