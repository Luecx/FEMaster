#pragma once
#include "../../../expression.h"
#include "../reference/reference_mapping.h"
#include "../kinematics/green_lagrange.h"

namespace unified_brick {
using namespace fem::tensor_expression;
// The material is deliberately not part of this graph. All quantities
// needed after its runtime evaluation are computed only once.
inline constexpr auto potential_kinematics = [](Graph& g) {
    auto X=g.variable<8,3>();
    auto u=g.variable<8,3>();
    auto xi=g.variable<3>();
    auto w=g.variable<>();
    auto [G,J]=reference_mapping(g,X,xi);
    auto F=g.identity<3>()+transpose(u)*G;
    auto E=green_lagrange(g,F);
    auto B=jacobian(E,u);
    return outputs(E,G,F,B,w*determinant(J));
};
}
