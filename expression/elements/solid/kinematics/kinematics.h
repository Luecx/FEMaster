#pragma once
#include "../../../expression.h"
#include "../reference/reference_mapping.h"
#include "green_lagrange.h"

namespace unified_brick {
using namespace fem::tensor_expression;
constexpr auto kinematics(Graph& g,auto X,auto u,auto xi) {
    auto [grad,J0] = reference_mapping(g,X,xi);
    auto F = g.identity<3>() + transpose(u)*grad;
    return std::pair{green_lagrange(g,F),J0};
}
}
