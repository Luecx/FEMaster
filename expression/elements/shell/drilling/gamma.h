#pragma once
#include "../../../expression.h"

namespace unified_shell {
using namespace fem::tensor_expression;

template<Expr Y,Expr V>
constexpr auto gamma(Y y,V na,V nb,V n) {
    auto x=reshape<Shape<4,Y::size/12>>(slice<0,Y::size/3>(y));
    auto a=reshape<Shape<4,Y::size/12>>(slice<Y::size/3,Y::size/3>(y));
    auto b=reshape<Shape<4,Y::size/12>>(slice<2*Y::size/3,Y::size/3>(y));
    return 0.5*(dot(transpose(a)*n,transpose(x)*nb)-
                dot(transpose(b)*n,transpose(x)*na));
}
}
