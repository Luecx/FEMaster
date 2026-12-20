#pragma once
#include "../expression.h"
#include "../elements/solid/kinematics/kinematics.h"

namespace unified_brick {
using namespace fem::tensor_expression;
inline constexpr auto definition = [](Graph& g) {
    auto X = g.variable<8,3>();
    auto u = g.variable<8,3>();
    auto xi = g.variable<3>();
    auto S = g.variable<6>();
    auto [E,J0] = kinematics(g,X,u,xi);
    auto B = jacobian(E,u);
    auto G = hessian(dot(S,E),u);
    return outputs(E,B,G,determinant(J0));
};

using SolidKernel = decltype(compile(definition));
}
