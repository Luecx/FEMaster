#pragma once
#include "hex8.h"
namespace brick::factored {
using namespace fem::expression;
using brick::X; using brick::u; using brick::xi; using brick::S; using brick::N;
inline constexpr auto dN = derivative(N,xi);
inline constexpr auto J0 = transpose(X)*dN;
inline constexpr auto grad = dN*inverse(J0);
inline constexpr auto F = identity<3>()+transpose(u)*grad;
template<Expr A> constexpr auto strain(A f) {
    auto e=constant<1,2>()*(transpose(f)*f-identity<3>());
    return stack(at<0>(e),at<4>(e),at<8>(e),constant<2>()*at<5>(e),constant<2>()*at<2>(e),constant<2>()*at<1>(e));
}
inline constexpr auto E=strain(F);
inline constexpr auto B=jacobian(E,u);
inline constexpr auto G=hessian(dot(S,E),u);
inline constexpr auto detJ=determinant(J0);
using Kernel=decltype(compile(inputs(X,u,xi,S),outputs(E,B,G,detJ)));
}
namespace brick::staged {
using namespace fem::expression;
using brick::X; using brick::u; using brick::xi; using brick::S;
inline constexpr auto dN=factored::dN;
using ShapeKernel=decltype(compile(inputs(xi),outputs(dN)));
inline constexpr auto grad=factored::grad;
inline constexpr auto detJ=factored::detJ;
using GeometryKernel=decltype(compile(inputs(X,xi),outputs(grad,detJ)));
inline constexpr auto g=variable<4,Shape<8,3>>();
inline constexpr auto F=identity<3>()+transpose(u)*g;
inline constexpr auto E=factored::strain(F);
inline constexpr auto B=jacobian(E,u);
inline constexpr auto G=hessian(dot(S,E),u);
using StrainKernel=decltype(compile(inputs(g,u,S),outputs(E,B,G)));
}
namespace brick::pullback {
using namespace fem::expression;
using brick::u; using brick::S; using staged::g;
inline constexpr auto F=variable<5,Shape<3,3>>();
inline constexpr auto E=factored::strain(F);
inline constexpr auto DF=jacobian(transpose(u)*g,u);
inline constexpr auto B=jacobian(E,F)*DF;
inline constexpr auto G=transpose(DF)*hessian(dot(S,E),F)*DF;
using Kernel=decltype(compile(inputs(F,g,S,u),outputs(E,B,G)));
}
