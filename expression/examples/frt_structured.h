#pragma once
#include "frt_shell4.h"
#include "../compiler/symmetric_quadratic.h"
namespace frt_structured {
using namespace fem::expression;
using frt_expression::scalar_slice;
inline constexpr auto y=variable<0,Shape<8>>();
inline constexpr auto nr=variable<1,Shape<8,4>>();
inline constexpr auto ns=variable<2,Shape<8,4>>();
inline constexpr auto n=variable<3,Shape<8,4>>();
inline constexpr auto deskew=variable<4,Shape<4,4>>();
inline constexpr auto mix=variable<5,Shape<16>>();
inline constexpr auto P=variable<6,Shape<4,9>>();
inline constexpr auto V=variable<7,Shape<4,4>>();
template<Index I> constexpr auto raw(){
    constexpr auto x=scalar_slice<0,4>(y);constexpr auto d=scalar_slice<4,4>(y);
    constexpr auto r=scalar_slice<4*I,4>(nr);constexpr auto s=scalar_slice<4*I,4>(ns);constexpr auto v=scalar_slice<4*I,4>(n);
    constexpr auto xr=dot(x,r);constexpr auto xs=dot(x,s);constexpr auto dr=dot(d,r);constexpr auto ds=dot(d,s);constexpr auto dv=dot(d,v);
    return stack(constant<1,2>()*xr*xr,constant<1,2>()*xs*xs,xr*xs,
                 xr*dr,xs*ds,xr*ds+xs*dr,xr*dv,xs*dv);
}
template<Index I> constexpr auto shear(){
    constexpr auto e=raw<I+4>();
    return dot(scalar_slice<4*I,4>(deskew),stack(at<0>(e),at<1>(e),at<2>(e),at<(I<2?6:7)>(e)));
}
template<Index I> constexpr auto strain(){
    constexpr auto e=raw<I>();
    constexpr auto p=reshape<Shape<3,3>>(scalar_slice<9*I,9>(P));
    constexpr auto v=reshape<Shape<2,2>>(scalar_slice<4*I,4>(V));
    constexpr auto m=p*scalar_slice<0,3>(e);constexpr auto b=p*scalar_slice<3,3>(e);
    constexpr auto t=v*stack(at<4*I>(mix)*shear<0>()+at<4*I+1>(mix)*shear<1>(),
                             at<4*I+2>(mix)*shear<2>()+at<4*I+3>(mix)*shear<3>());
    return stack(at<0>(m),at<1>(m),at<2>(m),at<0>(b),at<1>(b),at<2>(b),at<0>(t),at<1>(t));
}
template<Expr A,Expr B,Expr C,Expr D,Index... I>
constexpr auto join(A a,B b,C c,D d,std::index_sequence<I...>){
    return stack(at<I>(a)...,at<I>(b)...,at<I>(c)...,at<I>(d)...);
}
inline constexpr auto E=join(strain<0>(),strain<1>(),strain<2>(),strain<3>(),std::make_index_sequence<8>{});
using StrainKernel=decltype(compile_symmetric_quadratic(E,y,nr,ns,n,deskew,mix,P,V));

namespace drill {
inline constexpr auto y=variable<0,Shape<12>>();
inline constexpr auto n=variable<1,Shape<4,4>>();
inline constexpr auto na=variable<2,Shape<4,4>>();
inline constexpr auto nb=variable<3,Shape<4,4>>();
template<Index I> constexpr auto gamma(){
    constexpr auto x=scalar_slice<0,4>(y);constexpr auto a=scalar_slice<4,4>(y);constexpr auto b=scalar_slice<8,4>(y);
    constexpr auto N=scalar_slice<4*I,4>(n);constexpr auto A=scalar_slice<4*I,4>(na);constexpr auto B=scalar_slice<4*I,4>(nb);
    return constant<1,2>()*(dot(a,N)*dot(x,B)-dot(b,N)*dot(x,A));
}
inline constexpr auto G=stack(gamma<0>(),gamma<1>(),gamma<2>(),gamma<3>());
using Kernel=decltype(compile_symmetric_quadratic(G,y,n,na,nb));
}
}
