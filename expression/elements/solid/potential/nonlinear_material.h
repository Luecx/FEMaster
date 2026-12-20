#pragma once
#include "../../../expression.h"

namespace unified_brick {
using namespace fem::tensor_expression;
// An example separately compiled material potential. E, C0 and beta are
// runtime values; stress and tangent follow from the same scalar energy.
inline constexpr auto nonlinear_material_potential = [](Graph& g) {
    auto E=g.variable<6>();
    auto C0=g.variable<6,6>();
    auto beta=g.variable<>();
    auto r=dot(E,E);
    auto psi=0.5*dot(E,C0*E)+0.25*beta*r*r;
    auto one=g.constant(1.);
    auto S=pullback(psi,E,one);
    auto C=contracted_hessian(psi,E,one);
    return outputs(psi,S,C);
};
}
