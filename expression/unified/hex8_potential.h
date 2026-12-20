#pragma once
#include "hex8.h"

namespace unified_brick {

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

} // namespace unified_brick
