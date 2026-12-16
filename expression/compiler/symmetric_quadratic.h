#pragma once
#include "quadratic.h"
namespace fem::expression {
// Generic homogeneous-quadratic coefficient extraction with only the upper
// triangle as symbolic outputs. All outputs share one scalar DAG.
// F may contain arbitrary many quadrature points or vector components.
template<class F,class V,class... P> class SymmetricQuadraticKernel {
    static_assert(QuadraticCertificate<F,V>::value,"not homogeneous quadratic");
    static constexpr Index N=V::size;
    static constexpr Index T=N*(N+1)/2;
    static consteval auto upper_indices(){
        std::array<Index,T> ids{};Index k=0;
        for(Index i=0;i<N;++i)for(Index j=i;j<N;++j)ids[k++]=i*N+j;
        return ids;
    }
    static constexpr auto upper=upper_indices();
    template<Index I,Index... J> static constexpr auto packed(std::index_sequence<J...>){
        constexpr auto H=hessian(at<I>(F{}),V{});
        return stack(at<upper[J]>(H)...);
    }
    template<Index... I> static constexpr auto derivatives(std::index_sequence<I...>){
        return outputs(packed<I>(std::make_index_sequence<T>{})...);
    }
    using K=decltype(compile(inputs(V{},P{}...),derivatives(std::make_index_sequence<F::size>{})));
    K kernel;
    template<Index... I> void evaluate_impl(std::array<Eigen::Matrix<double,N,N>,F::size>& out,std::index_sequence<I...>){
        std::array<Tensor<Shape<T>>,F::size> dense;
        kernel.evaluate_into({dense[I].values.data()...});
        for(Index f=0;f<F::size;++f){
            Index k=0;
            for(Index i=0;i<N;++i)for(Index j=i;j<N;++j){
                const double v=dense[f][k++];out[f](i,j)=out[f](j,i)=v;
            }
        }
    }
public:
    using Coefficients=std::array<Eigen::Matrix<double,N,N>,F::size>;
    static constexpr Index steps=K::full_steps;
    template<class T0,class S> void bind(T0 t,const Tensor<S>& x){kernel.bind(t,x);}
    void coefficients(Coefficients& out){evaluate_impl(out,std::make_index_sequence<F::size>{});}
};
template<Expr F,Index I,class S,Expr... P>
constexpr auto compile_symmetric_quadratic(F,Variable<I,S>,P...){
    return SymmetricQuadraticKernel<F,Variable<I,S>,P...>{};
}
}
