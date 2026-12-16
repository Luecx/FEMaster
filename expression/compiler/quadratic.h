#pragma once
#include "kernel.h"
#include <Eigen/Dense>
#include <array>
#include <utility>
namespace fem::expression {
// Generic homogeneous-quadratic specialization for scalar/vector expressions.
// Prove that the Hessian is independent of the differentiation variable,
// and that value and gradient vanish at zero. Other expressions can use
// ordinary compile(inputs(...), outputs(E,jacobian(E,q),hessian(...))).
template<class F,class V> struct QuadraticCertificate {
    static consteval bool check(){
        detail::Graph g;
        auto y=detail::lower<V>(g);
        auto f=detail::lower<F>(g);
        // Degree analysis of the original DAG, relative to V only.
        // Bitset of possible degrees, saturated at degree >=3.
        std::array<unsigned char,detail::Graph::capacity> degree{};
        for(detail::Id i=0;i<g.count;++i){
            const auto n=g.nodes[i];
            if(n.op==detail::Op::constant)degree[i]=n.value==0?0:1;
            else if(n.op==detail::Op::input){
                bool active=false;for(auto id:y)if(id==i)active=true;
                degree[i]=active?2:1;
            }else if(n.op==detail::Op::add||n.op==detail::Op::sub)degree[i]=degree[n.a]|degree[n.b];
            else if(n.op==detail::Op::mul){
                unsigned mask=0;
                for(unsigned a=0;a<4;++a)for(unsigned b=0;b<4;++b)
                    if((degree[n.a]&(1u<<a))&&(degree[n.b]&(1u<<b)))
                        mask|=1u<<((a+b<3)?a+b:3);
                degree[i]=mask;
            }else if(n.op==detail::Op::div){
                if(degree[n.b]==1)degree[i]=degree[n.a];else degree[i]=8;
            }else degree[i]=degree[n.a]==1?1:8;
        }
        for(auto id:f)if(degree[id]&~4u)return false;
        return true;
    }
    static constexpr bool value=check();
};
template<class F,class V,class... P> class QuadraticKernel {
    static_assert(QuadraticCertificate<F,V>::value,"expression is not provably homogeneous quadratic");
    template<Index... I> static constexpr auto derivatives(std::index_sequence<I...>){
        return outputs(hessian(at<I>(F{}),V{})...);
    }
    // A scalar is also valid as at<0>(scalar).
    using K=decltype(compile(inputs(V{},P{}...),derivatives(std::make_index_sequence<F::size>{})));
    template<Index... I> static consteval bool independent(std::index_sequence<I...>){
        return (K::template independent_of<I,V::id>&&...);
    }
    static_assert(independent(std::make_index_sequence<F::size>{}),"Hessian depends on state");
    K kernel;
    template<Index... I> void evaluate_impl(std::array<Eigen::Matrix<double,V::size,V::size>,F::size>& out,std::index_sequence<I...>){
        // All coefficient outputs in a single fused schedule.
        std::array<Tensor<Shape<V::size,V::size>>,F::size> dense;
        kernel.evaluate_into({dense[I].values.data()...});
        ((out[I]=Eigen::Map<const Eigen::Matrix<double,V::size,V::size,Eigen::RowMajor>>(dense[I].values.data())),...);
    }
public:
    using Coefficients=std::array<Eigen::Matrix<double,V::size,V::size>,F::size>;
    static constexpr Index steps=K::full_steps;
    template<class T,class S> void bind(T t,const Tensor<S>& x){kernel.bind(t,x);}
    void evaluate(Coefficients& out){evaluate_impl(out,std::make_index_sequence<F::size>{});}
};
template<Expr F,Index I,class S,Expr... P>
constexpr auto compile_quadratic(F,Variable<I,S>,P...){
    return QuadraticKernel<F,Variable<I,S>,P...>{};
}
}
