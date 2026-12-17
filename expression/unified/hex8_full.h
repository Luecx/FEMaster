#pragma once
#include "hex8.h"

namespace unified_brick {

// Total-Lagrangian tangent for the material law S=C E. C is an input,
// with no assumed symmetry or structural zeros. Engineering Voigt ordering.
inline constexpr auto full_definition = [](Graph& g) {
    auto X = g.variable<8,3>();
    auto u = g.variable<8,3>();
    auto xi = g.variable<3>();
    auto C = g.variable<6,6>();
    auto w = g.variable<>();
    auto [E,J0] = kinematics(g,X,u,xi);

    auto S = C*E;
    auto B = jacobian(E,u);
    auto Kmat = transpose(B)*(C*B);

    // Partial derivative of B, contracted with the CURRENT PK2 stress.
    // Do not differentiate S here (that contribution is already in Kmat).
    auto dB = reshape<Shape<6,24*24>>(derivative(B,u));
    auto Kgeo = symmetric(reshape<Shape<24,24>>(transpose(dB)*S));
    auto K = (w*determinant(J0))*(Kmat+Kgeo);

    // The production solid returns a column-major matrix; tensor storage
    // is row-major, so transpose only at the output boundary.
    return outputs(transpose(K));
};

using FullSolidKernel = decltype(compile(full_definition));

} // namespace unified_brick
