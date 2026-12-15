#pragma once
#include "../expression.h"
#include <utility>
namespace brick {
using namespace fem::expression;
inline constexpr int signs[8][3]={{-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},{-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1}};
template<Index I,Expr Xi> constexpr auto shape_function(Xi xi){
    return constant<1,8>()*(constant<1>()+constant<signs[I][0]>()*at<0>(xi))
        *(constant<1>()+constant<signs[I][1]>()*at<1>(xi))
        *(constant<1>()+constant<signs[I][2]>()*at<2>(xi));
}
template<Expr Xi> constexpr auto shape_hex8(Xi xi){return [&]<Index... I>(std::index_sequence<I...>){return stack(shape_function<I>(xi)...);}(std::make_index_sequence<8>{});}
inline constexpr auto X=variable<0,Shape<8,3>>();
inline constexpr auto u=variable<1,Shape<8,3>>();
inline constexpr auto xi=variable<2,Shape<3>>();
inline constexpr auto S=variable<3,Shape<6>>();
inline constexpr auto N=shape_hex8(xi);
inline constexpr auto J0=derivative(transpose(X)*N,xi);
inline constexpr auto J=derivative(transpose(X+u)*N,xi);
inline constexpr auto F=J*inverse(J0);
inline constexpr auto e=constant<1,2>()*(transpose(F)*F-identity<3>());
// FEMaster engineering shear order: xx, yy, zz, yz, xz, xy.
inline constexpr auto E=stack(at<0>(e),at<4>(e),at<8>(e),constant<2>()*at<5>(e),constant<2>()*at<2>(e),constant<2>()*at<1>(e));
inline constexpr auto B=jacobian(E,u);
inline constexpr auto Kgeo=hessian(dot(S,E),u);
inline constexpr auto detJ=determinant(J0);
using SolidKernel=decltype(compile(inputs(X,u,xi,S),outputs(E,B,Kgeo,detJ)));
inline Tensor<Shape<8,3>> coordinates(){Tensor<Shape<8,3>> r;for(Index i=0;i<24;++i)r[i]=signs[i/3][i%3];return r;}
}
