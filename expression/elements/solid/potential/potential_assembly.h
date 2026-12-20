#pragma once
#include "../../../expression.h"
#include "../kinematics/green_lagrange.h"

namespace unified_brick {
using namespace fem::tensor_expression;
// Stress and tangent are independent runtime inputs from a potential.
// The geometric contribution differentiates the already contracted
// gradient of <S,E>. No six-component displacement Hessian is built.
inline constexpr auto potential_assembly=[](Graph& g) {
    auto G=g.variable<8,3>();
    auto F=g.variable<3,3>();
    auto B=g.variable<6,24>();
    auto S=g.variable<6>();
    auto C=g.variable<6,6>();
    auto omega=g.variable<>();
    auto u=g.variable<8,3>();
    auto e=green_lagrange(g,g.identity<3>()+transpose(u)*G);
    auto Kgeo=contracted_hessian(e,u,S);

    auto P=pullback(green_lagrange(g,F),F,S);
    auto force=omega*(G*transpose(P));
    auto Kmat=transpose(B)*(C*B);
    // C is the Hessian of a scalar material potential.
    auto K=symmetric(omega*(symmetric(Kmat)+Kgeo));
    return outputs(reshape<Shape<24>>(force),transpose(K));
};
}
