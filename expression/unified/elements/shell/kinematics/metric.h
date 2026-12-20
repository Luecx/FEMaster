#pragma once
#include "../../../expression.h"

namespace unified_shell {
using namespace fem::tensor_expression;

// Compatible generalized strain before MITC interpolation and reference
// transforms. The current and reference Cartesian fields are 4 positions
// followed by 4 directors. The same definition handles all sample points.
template<Expr Y,Expr V>
constexpr auto metric(Y y,V nr,V ns,V n) {
    auto x=reshape<Shape<4,Y::size/8>>(slice<0,Y::size/2>(y));
    auto d=reshape<Shape<4,Y::size/8>>(slice<Y::size/2,Y::size/2>(y));
    auto xr=transpose(x)*nr, xs=transpose(x)*ns;
    auto dr=transpose(d)*nr, ds=transpose(d)*ns, dv=transpose(d)*n;
    return stack(0.5*dot(xr,xr),0.5*dot(xs,xs),dot(xr,xs),
                 dot(xr,dr),dot(xs,ds),dot(xr,ds)+dot(xs,dr),
                 dot(xr,dv),dot(xs,dv));
}
}
