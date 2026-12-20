#pragma once
#include "../../../expression.h"
#include "../kinematics/green_lagrange.h"

namespace unified_brick {
using namespace fem::tensor_expression;
// Stress and tangent are independent runtime inputs from a potential.
// The geometric contribution differentiates the already contracted
// gradient of <S,E>. No six-component displacement Hessian is built.
template<bool Symmetric>
constexpr auto potential_assembly_graph(Graph& g) {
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
    if constexpr (Symmetric) {
        // C is the Hessian of a scalar material potential. This is an
        // explicit contract of this assembly variant, not a dense-matrix
        // assumption made by the generic code generator.
        auto K=symmetric(omega*(symmetric(Kmat)+Kgeo));
        return outputs(reshape<Shape<24>>(force),transpose(K));
    } else {
        auto K=omega*(Kmat+Kgeo);
        return outputs(reshape<Shape<24>>(force),transpose(K));
    }
}
inline constexpr auto potential_assembly=[](Graph& g) {return potential_assembly_graph<false>(g);};
inline constexpr auto potential_assembly_symmetric=[](Graph& g) {return potential_assembly_graph<true>(g);};
}
