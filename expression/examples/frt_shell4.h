#pragma once
#include "../expression.h"
#include <utility>

// One Cartesian component of the vector-valued shell kinematics.
// The physical strain is the sum over three Cartesian components.
// Symbolic Hessians of these homogeneous quadratic expressions are constant
// for a fixed reference interpolation point. No hand-coded strain derivatives.
namespace frt_expression {
using namespace fem::expression;
template<Index Start,Expr A,Index... I>
constexpr auto slice_impl(A a,std::index_sequence<I...>){return stack(at<Start+I>(a)...);}
template<Index Start,Index Count,Expr A>
constexpr auto scalar_slice(A a){return slice_impl<Start>(a,std::make_index_sequence<Count>{});}
namespace compatible {
inline constexpr auto y=variable<0,Shape<8>>();
inline constexpr auto nr=variable<1,Shape<4>>();
inline constexpr auto ns=variable<2,Shape<4>>();
inline constexpr auto n=variable<3,Shape<4>>();
inline constexpr auto weights=variable<4,Shape<8>>();
inline constexpr auto x=scalar_slice<0,4>(y);
inline constexpr auto d=scalar_slice<4,4>(y);
inline constexpr auto xr=dot(x,nr);
inline constexpr auto xs=dot(x,ns);
inline constexpr auto dr=dot(d,nr);
inline constexpr auto ds=dot(d,ns);
inline constexpr auto dv=dot(d,n);
inline constexpr auto strain=stack(
    constant<1,2>()*xr*xr,
    constant<1,2>()*xs*xs,
    xr*xs,
    xr*dr,
    xs*ds,
    xr*ds+xs*dr,
    xr*dv,
    xs*dv
);
inline constexpr auto H=hessian(dot(weights,strain),y);
using Kernel=decltype(compile(inputs(y,nr,ns,n,weights),outputs(H)));
}
namespace drilling {
inline constexpr auto y=variable<0,Shape<12>>();
inline constexpr auto na=variable<1,Shape<4>>();
inline constexpr auto nb=variable<2,Shape<4>>();
inline constexpr auto n=variable<3,Shape<4>>();
inline constexpr auto x=scalar_slice<0,4>(y);
inline constexpr auto a1=scalar_slice<4,4>(y);
inline constexpr auto a2=scalar_slice<8,4>(y);
inline constexpr auto gamma=constant<1,2>()*(dot(a1,n)*dot(x,nb)-dot(a2,n)*dot(x,na));
inline constexpr auto H=hessian(gamma,y);
using Kernel=decltype(compile(inputs(y,na,nb,n),outputs(H)));
}
}
