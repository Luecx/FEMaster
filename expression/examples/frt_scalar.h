#pragma once
#include "../expression.h"
#include "../nodes/rotation.h"
namespace frt_scalar {
using namespace fem::expression;
inline constexpr auto q=variable<0,Shape<24>>();
inline constexpr auto X=variable<1,Shape<4,3>>();
inline constexpr auto D=variable<2,Shape<4,3>>();
inline constexpr auto N=variable<3,Shape<5,4>>();
inline constexpr auto Nr=variable<4,Shape<5,4>>();
inline constexpr auto Ns=variable<5,Shape<5,4>>();
inline constexpr auto deskew=variable<6,Shape<4,4>>();
inline constexpr auto mix=variable<7,Shape<4>>();
inline constexpr auto P=variable<8,Shape<3,3>>();
inline constexpr auto V=variable<9,Shape<2,2>>();
inline constexpr auto S=variable<10,Shape<8>>();
inline constexpr auto A=variable<11,Shape<3>>();
inline constexpr auto B=variable<12,Shape<3>>();
inline constexpr auto na=variable<13,Shape<4>>();
inline constexpr auto nb=variable<14,Shape<4>>();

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
    constexpr auto e=compatible<T+1>();
    return dot(scalar_slice<4*T,4>(deskew),stack(at<0>(e),at<1>(e),at<2>(e),at<(T<2?6:7)>(e)));
}
// The actual MITC4 forward interpolation. No separate derivative or adjoint.
inline constexpr auto raw=compatible<0>();
inline constexpr auto membrane=P*scalar_slice<0,3>(raw);
inline constexpr auto bending=P*scalar_slice<3,3>(raw);
inline constexpr auto transverse=V*stack(at<0>(mix)*shear<0>()+at<1>(mix)*shear<1>(),
                                       at<2>(mix)*shear<2>()+at<3>(mix)*shear<3>());
inline constexpr auto E=stack(at<0>(membrane),at<1>(membrane),at<2>(membrane),
    at<0>(bending),at<1>(bending),at<2>(bending),at<0>(transverse),at<1>(transverse));
inline constexpr auto J=jacobian(E,q);
inline constexpr auto G=reverse_hessian(dot(S,E),q);
using StrainKernel=decltype(compile(inputs(q,X,D,N,Nr,Ns,deskew,mix,P,V,S),outputs(E,J,G)));

inline constexpr auto a1=rotate_repeated(A);inline constexpr auto a2=rotate_repeated(B);
inline constexpr auto gamma=constant<1,2>()*(
    dot(transpose(a1)*scalar_slice<0,4>(N),transpose(x)*nb)-
    dot(transpose(a2)*scalar_slice<0,4>(N),transpose(x)*na));
inline constexpr auto energy=constant<1,2>()*gamma*gamma;
inline constexpr auto force=jacobian(energy,q);
inline constexpr auto tangent=reverse_hessian(energy,q);
using DrillKernel=decltype(compile(inputs(q,X,A,B,N,na,nb),outputs(force,tangent)));
}
