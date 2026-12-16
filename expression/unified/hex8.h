#pragma once
#include "expression.h"

namespace unified_brick {
using namespace fem::tensor_expression;

inline constexpr int signs[8][3] = {
    {-1,-1,-1}, {1,-1,-1}, {1,1,-1}, {-1,1,-1},
    {-1,-1, 1}, {1,-1, 1}, {1,1, 1}, {-1,1, 1}
};

template<Index I, Expr Xi>
constexpr auto shape_function(Xi xi) {
    return constant<1,8>()
         * (constant<1>() + constant<signs[I][0]>() * at<0>(xi))
         * (constant<1>() + constant<signs[I][1]>() * at<1>(xi))
         * (constant<1>() + constant<signs[I][2]>() * at<2>(xi));
}

template<Expr Xi, Index... I>
constexpr auto shape_functions(Xi xi, std::index_sequence<I...>) {
    return stack(shape_function<I>(xi)...);
}

inline constexpr auto X = variable<0, Shape<8,3>>();
inline constexpr auto u = variable<1, Shape<8,3>>();
inline constexpr auto xi = variable<2, Shape<3>>();
inline constexpr auto S = variable<3, Shape<6>>();

inline constexpr auto N = shape_functions(xi, std::make_index_sequence<8>{});
inline constexpr auto dN = derivative(N, xi);
inline constexpr auto J0 = transpose(X) * dN;
inline constexpr auto grad = dN * inverse(J0);
inline constexpr auto F = identity<3>() + transpose(u) * grad;
inline constexpr auto e = constant<1,2>() * (transpose(F) * F - identity<3>());

// Engineering shear convention: xx, yy, zz, yz, xz, xy.
inline constexpr auto E = stack(
    at<0>(e), at<4>(e), at<8>(e),
    constant<2>() * at<5>(e),
    constant<2>() * at<2>(e),
    constant<2>() * at<1>(e)
);
inline constexpr auto B = jacobian(E, u);
inline constexpr auto G = hessian(dot(S,E), u);
inline constexpr auto detJ = determinant(J0);

using SolidKernel = decltype(compile(inputs(X,u,xi,S), outputs(E,B,G,detJ)));

} // namespace unified_brick
