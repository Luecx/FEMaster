#pragma once
#include "../../../expression.h"
#include "../../../operations/sample.h"

namespace unified_shell::complete {
using namespace fem::tensor_expression;

template<Index I,Expr M,Expr E,Expr S>
constexpr auto local_strain(M local,E e,S shear) {
    // The local reference map has two identical 3x3 blocks and a 2x2
    // shear block; preserve structural zeros and repeated coefficients.
    auto L=sample<I,8>(local);
    auto P=block<0,0,3,3>(L);
    auto V=block<6,6,2,2>(L);
    return concatenate<0>(P*slice<0,3>(e),P*slice<3,3>(e),V*shear);
}
}
