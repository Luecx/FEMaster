#pragma once
#include "../expression.h"
#include "../nodes/rotation.h"
namespace frt_all_ip {
using namespace fem::expression;
inline constexpr auto q=variable<0,Shape<24>>();
inline constexpr auto X=variable<1,Shape<4,3>>();
inline constexpr auto D=variable<2,Shape<4,3>>();
inline constexpr auto N=variable<3,Shape<8,4>>();
inline constexpr auto Nr=variable<4,Shape<8,4>>();
inline constexpr auto Ns=variable<5,Shape<8,4>>();
inline constexpr auto deskew=variable<6,Shape<4,4>>();
inline constexpr auto mix=variable<7,Shape<16>>();
inline constexpr auto P=variable<8,Shape<4,9>>();
inline constexpr auto V=variable<9,Shape<4,4>>();
inline constexpr auto S=variable<10,Shape<32>>();
inline constexpr auto A=variable<11,Shape<12>>();
inline constexpr auto B=variable<12,Shape<12>>();
inline constexpr auto na=variable<13,Shape<16>>();
inline constexpr auto nb=variable<14,Shape<16>>();

template<Index Start,Expr T,Index... I>
constexpr auto slice_impl(T t,std::index_sequence<I...>){return stack(at<Start+I>(t)...);}
template<Index Start,Index Count,Expr T>
constexpr auto scalar_slice(T t){return slice_impl<Start>(t,std::make_index_sequence<Count>{});}
template<Expr U,Expr W,Expr Y,Expr Z>
constexpr auto rows(U u,W w,Y y,Z z){
    return reshape<Shape<4,3>>(stack(at<0>(u),at<1>(u),at<2>(u),
        at<0>(w),at<1>(w),at<2>(w),at<0>(y),at<1>(y),at<2>(y),
        at<0>(z),at<1>(z),at<2>(z)));
}
inline constexpr auto u=rows(scalar_slice<0,3>(q),scalar_slice<6,3>(q),scalar_slice<12,3>(q),scalar_slice<18,3>(q));
inline constexpr auto x=X+u;
template<Expr R> constexpr auto rotated_rows(R r){
    return rows(rotate(scalar_slice<3,3>(q),scalar_slice<0,3>(r)),
                rotate(scalar_slice<9,3>(q),scalar_slice<3,3>(r)),
                rotate(scalar_slice<15,3>(q),scalar_slice<6,3>(r)),
                rotate(scalar_slice<21,3>(q),scalar_slice<9,3>(r)));
}
template<Expr R> constexpr auto rotate_repeated(R r){
    return rows(rotate(scalar_slice<3,3>(q),r),rotate(scalar_slice<9,3>(q),r),
                rotate(scalar_slice<15,3>(q),r),rotate(scalar_slice<21,3>(q),r));
}
inline constexpr auto d=rotated_rows(D);
template<Index Point,Expr C,Expr R>
constexpr auto metric(C c,R r){
    const auto nr=scalar_slice<4*Point,4>(Nr);const auto ns=scalar_slice<4*Point,4>(Ns);const auto n=scalar_slice<4*Point,4>(N);
    const auto xr=transpose(c)*nr;const auto xs=transpose(c)*ns;
    const auto dr=transpose(r)*nr;const auto ds=transpose(r)*ns;const auto dv=transpose(r)*n;
    return stack(constant<1,2>()*dot(xr,xr),constant<1,2>()*dot(xs,xs),dot(xr,xs),
                 dot(xr,dr),dot(xs,ds),dot(xr,ds)+dot(xs,dr),dot(xr,dv),dot(xs,dv));
}
template<Index Point> constexpr auto compatible(){return metric<Point>(x,d)-metric<Point>(X,D);}
template<Index T> constexpr auto shear(){
    constexpr auto e=compatible<T+4>();
    return dot(scalar_slice<4*T,4>(deskew),stack(at<0>(e),at<1>(e),at<2>(e),at<(T<2?6:7)>(e)));
}
// All four integration points share the same nodal and tying-point DAG.
template<Index I> constexpr auto strain(){
    constexpr auto raw=compatible<I>();
    constexpr auto p=reshape<Shape<3,3>>(scalar_slice<9*I,9>(P));
    constexpr auto v=reshape<Shape<2,2>>(scalar_slice<4*I,4>(V));
    constexpr auto m=p*scalar_slice<0,3>(raw);
    constexpr auto b=p*scalar_slice<3,3>(raw);
    constexpr auto t=v*stack(at<4*I>(mix)*shear<0>()+at<4*I+1>(mix)*shear<1>(),
                             at<4*I+2>(mix)*shear<2>()+at<4*I+3>(mix)*shear<3>());
    return stack(at<0>(m),at<1>(m),at<2>(m),at<0>(b),at<1>(b),at<2>(b),at<0>(t),at<1>(t));
}
template<Expr U,Expr W,Expr Y,Expr Z,Index... I>
constexpr auto concat_impl(U u,W w,Y y,Z z,std::index_sequence<I...>){
    return stack(at<I>(u)...,at<I>(w)...,at<I>(y)...,at<I>(z)...);
}
template<Expr U,Expr W,Expr Y,Expr Z>
constexpr auto concat(U u,W w,Y y,Z z){
    static_assert(U::size==W::size&&U::size==Y::size&&U::size==Z::size);
    return concat_impl(u,w,y,z,std::make_index_sequence<U::size>{});
}
inline constexpr auto E=concat(strain<0>(),strain<1>(),strain<2>(),strain<3>());
inline constexpr auto J=jacobian(E,q);
// S is already multiplied by the quadrature weight and detJ.
inline constexpr auto G=reverse_hessian(dot(S,E),q);
inline constexpr auto strain_inputs=inputs(q,X,D,N,Nr,Ns,deskew,mix,P,V,S);
inline constexpr auto strain_outputs=outputs(E,J,G);
#ifndef FEM_EXPRESSION_GRAPH_ONLY
using StrainKernel=decltype(compile(strain_inputs,strain_outputs));
#endif

inline constexpr auto kd=variable<15,Shape<4>>();
template<Index I> constexpr auto drilling_energy(){
    constexpr auto a1=rotate_repeated(scalar_slice<3*I,3>(A));
    constexpr auto a2=rotate_repeated(scalar_slice<3*I,3>(B));
    constexpr auto n=scalar_slice<4*I,4>(N);
    constexpr auto gamma=constant<1,2>()*(
        dot(transpose(a1)*n,transpose(x)*scalar_slice<4*I,4>(nb))-
        dot(transpose(a2)*n,transpose(x)*scalar_slice<4*I,4>(na)));
    return constant<1,2>()*at<I>(kd)*gamma*gamma;
}
inline constexpr auto energy=drilling_energy<0>()+drilling_energy<1>()+
                             drilling_energy<2>()+drilling_energy<3>();
inline constexpr auto force=jacobian(energy,q);
inline constexpr auto tangent=reverse_hessian(energy,q);
inline constexpr auto drill_inputs=inputs(q,X,A,B,N,na,nb,kd);
inline constexpr auto drill_outputs=outputs(force,tangent);
#ifndef FEM_EXPRESSION_GRAPH_ONLY
using DrillKernel=decltype(compile(drill_inputs,drill_outputs));
#endif
}
