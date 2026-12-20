#pragma once
#include "../../../expression.h"
#include "raw.h"
#include "../../../operations/sample.h"

namespace unified_shell::complete {
using namespace fem::tensor_expression;

template<Index I,Index Component,Expr Y,Expr N,Expr E0,Expr M>
constexpr auto tying(Y y,N n,N nr,N ns,E0 ref,M deskew) {
    // Only the corresponding shear component is sampled. The reference
    // deskew map has a membrane coupling and one diagonal shear coefficient.
    auto e=raw<I>(y,n,nr,ns,ref);
    auto L=sample<I,8>(deskew);
    return dot(slice<8*Component,3>(L),slice<0,3>(e))
         + coefficient<Component,Component>(L)*at<Component>(e);
}
}
