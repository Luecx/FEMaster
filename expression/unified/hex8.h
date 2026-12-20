#pragma once
#include "expression.h"

namespace unified_brick {
using namespace fem::tensor_expression;

// Common reference mapping.
constexpr auto reference_mapping(Graph& g,auto X,auto xi) {
    // Evaluate the eight trilinear shape functions together as a vector.
    auto m = g.constant(-1.);
    auto p = g.constant(1.);
    auto r = stack(m,p,p,m,m,p,p,m);
    auto s = stack(m,m,p,p,m,m,p,p);
    auto t = stack(m,m,m,m,p,p,p,p);
    auto N = 0.125*hadamard(hadamard(1.+r*at<0>(xi),1.+s*at<1>(xi)),1.+t*at<2>(xi));
    auto dN = derivative(N,xi);
    auto J0 = transpose(X)*dN;
    auto grad = dN*inverse(J0);
    return std::pair{grad,J0};
}

constexpr auto green_lagrange(Graph& g,auto F) {
    auto e = 0.5*(transpose(F)*F-g.identity<3>());

    // Engineering shear convention: xx, yy, zz, yz, xz, xy.
    auto E = stack(at<0>(e),at<4>(e),at<8>(e),2.*at<5>(e),2.*at<2>(e),2.*at<1>(e));
    return E;
}

constexpr auto kinematics(Graph& g,auto X,auto u,auto xi) {
    auto [grad,J0] = reference_mapping(g,X,xi);
    auto F = g.identity<3>() + transpose(u)*grad;
    return std::pair{green_lagrange(g,F),J0};
}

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

} // namespace unified_brick
