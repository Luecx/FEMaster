#pragma once
#include "expression.h"

namespace unified_shell {
using namespace fem::tensor_expression;

// One nodal rotation, evaluated once per node and shared by every point.
inline constexpr auto rotation_kernel=[](Graph& g) {
    auto theta=g.variable<3>();
    auto I=g.identity<3>();
    auto R=transpose(stack(rotate(theta,slice<0,3>(I)),
                           rotate(theta,slice<3,3>(I)),
                           rotate(theta,slice<6,3>(I))));
    auto dR=derivative(R,theta);
    return outputs(R,dR,derivative(dR,theta));
};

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
inline constexpr auto compatible_kernel=[](Graph& g) {
    auto y=g.variable<8,3>();
    auto nr=g.variable<4>(),ns=g.variable<4>(),n=g.variable<4>();
    auto E=metric(y,nr,ns,n);
    return outputs(E,jacobian(E,y));
};
// Cartesian components are independent and identical: a single 8x8
// contracted Hessian represents the full Cartesian 24x24 Hessian.
inline constexpr auto geometric_kernel=[](Graph& g) {
    auto y=g.variable<8>();
    auto nr=g.variable<4>(),ns=g.variable<4>(),n=g.variable<4>();
    auto S=g.variable<8>();
    return outputs(contracted_hessian(metric(y,nr,ns,n),y,S));
};

template<Expr Y,Expr V>
constexpr auto gamma(Y y,V na,V nb,V n) {
    auto x=reshape<Shape<4,Y::size/12>>(slice<0,Y::size/3>(y));
    auto a=reshape<Shape<4,Y::size/12>>(slice<Y::size/3,Y::size/3>(y));
    auto b=reshape<Shape<4,Y::size/12>>(slice<2*Y::size/3,Y::size/3>(y));
    return 0.5*(dot(transpose(a)*n,transpose(x)*nb)-
                dot(transpose(b)*n,transpose(x)*na));
}
inline constexpr auto drilling_kernel=[](Graph& g) {
    auto y=g.variable<12,3>();
    auto na=g.variable<4>(),nb=g.variable<4>(),n=g.variable<4>();
    auto v=gamma(y,na,nb,n);
    return outputs(v,pullback(v,y,g.constant(1.)));
};
inline constexpr auto drilling_hessian=[](Graph& g) {
    auto y=g.variable<12>();
    auto na=g.variable<4>(),nb=g.variable<4>(),n=g.variable<4>();
    return outputs(contracted_hessian(gamma(y,na,nb,n),y,g.constant(1.)));
};

// Independent linear section potential, matching the earlier FRT benchmark.
inline constexpr auto section_kernel=[](Graph& g) {
    auto E=g.variable<8>();
    auto C=g.variable<8,8>();
    auto psi=0.5*dot(E,C*E);
    return outputs(psi,pullback(psi,E,g.constant(1.)));
};
inline constexpr auto material_assembly=[](Graph& g) {
    auto B=g.variable<8,24>();
    auto C=g.variable<8,8>();
    auto S=g.variable<8>();
    auto w=g.variable<>();
    auto f=w*(transpose(B)*S);
    auto K=symmetric(w*symmetric(transpose(B)*(C*B)));
    return outputs(f,K);
};
}
