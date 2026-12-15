#pragma once
#include "hybrid_hex8.h"
namespace brick::structured {
using namespace fem::expression;
using brick::S;
using brick::pullback::F;
inline constexpr auto E=factored::strain(F);
inline constexpr auto D=jacobian(E,F);
inline constexpr auto H=hessian(dot(S,E),F);
using LocalKernel=decltype(compile(inputs(F,S),outputs(E,D,H)));
template<Index... I> consteval bool block_structure(std::index_sequence<I...>){
    return (( (I/9/3==I%9/3)
        ? LocalKernel::template identical_components<2,I,(I/9%3)*9+I%3>
        : !LocalKernel::template sparsity<2>[I]) && ...);
}
static_assert(block_structure(std::make_index_sequence<81>{}),"local Hessian does not have repeated diagonal blocks");
// The affine map dF_ij/du_ap = delta_ip * grad_aj has three independent
// row blocks. Keep these blocks through the pullback instead of forming DF.
// Local Hessian H is derived symbolically, not handwritten.
template<class G,class B,class K> void pullback(const G& grad,const Tensor<Shape<6,9>>& D,
        const Tensor<Shape<9,9>>& H,B& b,K& k) {
    using M83=Eigen::Matrix<double,8,3>;
    using M63=Eigen::Matrix<double,6,3>;
    using M68=Eigen::Matrix<double,6,8>;
    using M3=Eigen::Matrix<double,3,3>;
    using M8=Eigen::Matrix<double,8,8>;
    for(int p=0;p<3;++p){
        M63 d;
        for(int i=0;i<6;++i)for(int j=0;j<3;++j)d(i,j)=D(i,3*p+j);
        const M68 block=d*grad.transpose();
        for(int i=0;i<6;++i)for(int a=0;a<8;++a)b(i,3*a+p)=block(i,a);
    }
    // For Green-Lagrange strain and fixed PK2 stress, H has three identical
    // diagonal 3x3 blocks and zero off-diagonal blocks. Enforce this property
    // at compile time via the local kernel's structural root IDs.
    M3 h;
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)h(i,j)=H(i,j);
    const M83 gh=grad*h;
    const M8 block=gh*grad.transpose();
    k.values.fill(0.0);
    for(int a=0;a<8;++a)for(int c=0;c<8;++c)for(int p=0;p<3;++p)k(3*a+p,3*c+p)=block(a,c);
}
}
