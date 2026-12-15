#pragma once
#include "structured_hex8.h"
#include "../compiler/quadratic.h"
namespace brick::compact {
using namespace fem::expression;
using brick::X;using brick::u;using brick::xi;using brick::S;
using brick::structured::LocalKernel;
static_assert(LocalKernel::template repeated_diagonal_blocks<2,3>);
static_assert(LocalKernel::template symmetric<2>);
static_assert(brick::SolidKernel::template scalar_identity_blocks<2,3>);
// A compile-time verified view over the first block; no 9x9 allocation.
template<class View,Index... J> auto first_block(const View& v,std::index_sequence<J...>){
    Eigen::Matrix<double,3,3,Eigen::RowMajor> h;
    ((h.data()[J]=v.template component<(J/3)*9+J%3>()),...);
    return h;
}
template<class View,Index... J> auto derivative_block(const View& v,Index p,std::index_sequence<J...>){
    Eigen::Matrix<double,6,3,Eigen::RowMajor> d;
    ((d.data()[J]=v[(J/3)*9+3*p+J%3]),...);
    return d;
}
template<class G,class B> auto pullback_block(const G& grad,const LocalKernel& local,B& b){
    auto d=local.view(brick::structured::D);
    auto h=first_block(local.view(brick::structured::H),std::make_index_sequence<9>{});
    for(int p=0;p<3;++p){
        const Eigen::Matrix<double,6,8> block=derivative_block(d,p,std::make_index_sequence<18>{})*grad.transpose();
        for(int i=0;i<6;++i)for(int a=0;a<8;++a)b(i,3*a+p)=block(i,a);
    }
    const Eigen::Matrix<double,8,3> gh=grad*h;
    return Eigen::Matrix<double,8,8>(gh*grad.transpose());
}
template<class M,class K> void expand(const M& block,K& k){
    k.values.fill(0.0);
    for(int a=0;a<8;++a)for(int b=0;b<8;++b)for(int p=0;p<3;++p)k(3*a+p,3*b+p)=block(a,b);
}
template<class M,class K> void accumulate(const M& block,K& k,double weight){
    for(int a=0;a<8;++a)for(int b=0;b<8;++b)for(int p=0;p<3;++p)k(3*a+p,3*b+p)+=weight*block(a,b);
}
}

namespace brick::generic {
using namespace fem::expression;
using brick::X;using brick::u;using brick::xi;using brick::S;
inline constexpr auto N=brick::N;
inline constexpr auto dN=derivative(N,xi);
inline constexpr auto J=transpose(X)*dN;
inline constexpr auto F=identity<3>()+transpose(u)*(dN*inverse(J));
inline constexpr auto E=factored::strain(F);
inline constexpr auto B=jacobian(E,u);
inline constexpr auto G=hessian(dot(S,E),u);
inline constexpr auto detJ=determinant(J);
using Kernel=decltype(compile(inputs(X,u,xi,S),outputs(E,B,G,detJ)));
}
