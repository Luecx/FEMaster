#pragma once
#include "quadratic.h"
namespace fem::expression {
// Unified local differentiation interface. A homogeneous quadratic expression
// is optimized automatically; otherwise use the ordinary symbolic DAG.
// State/parameter separation is an explicit mathematical choice, not a
// cache or optimization policy. All numerical data are invocation-local.
template<class V> struct Differentiate {};
template<Index I,class S> constexpr auto wrt(Variable<I,S>){return Differentiate<Variable<I,S>>{};}

template<class F,class V,class... P> class DifferentialKernel {
    static constexpr bool quadratic=QuadraticCertificate<F,V>::value;
    static constexpr auto f=F{};
    static constexpr auto v=V{};
    static constexpr auto D=jacobian(f,v);
    template<Index... I> static constexpr auto all_outputs(std::index_sequence<I...>){
        return outputs(f,D,hessian(at<I>(f),v)...);
    }
    static constexpr auto make_backend(){
        if constexpr(quadratic)return QuadraticKernel<F,V,P...>{};
        else return compile(inputs(V{},P{}...),all_outputs(std::make_index_sequence<F::size>{}));
    }
    using Storage=decltype(make_backend());
    Storage kernel;
    template<Index... I> void unpack_hessians(std::array<Eigen::Matrix<double,V::size,V::size>,F::size>& out,std::index_sequence<I...>){
        ((out[I]=Eigen::Map<const Eigen::Matrix<double,V::size,V::size,Eigen::RowMajor>>(
            kernel.template get_unrolled<I+2>().values.data())),...);
    }
public:
    using Coefficients=std::array<Eigen::Matrix<double,V::size,V::size>,F::size>;
    using Value=Eigen::Matrix<double,F::size,1>;
    using Jacobian=Eigen::Matrix<double,F::size,V::size>;
    static constexpr bool homogeneous_quadratic=quadratic;
    template<class T,class S> void bind(T t,const Tensor<S>& x){kernel.bind(t,x);}
    // Extract the constant Hessian of a provably homogeneous quadratic map.
    // Only the generic compiler's linear-operator lowering needs this API.
    void coefficients(Coefficients& out) requires(quadratic){kernel.evaluate(out);}
    void evaluate(const Tensor<typename V::shape>& state,Value& out,Jacobian& J,Coefficients& H){
        if constexpr(quadratic){
            kernel.evaluate(H);
            const Eigen::Map<const Eigen::Matrix<double,V::size,1>> x(state.values.data());
            for(Index i=0;i<F::size;++i){
                J.row(i)=(H[i]*x).transpose();
                out(i)=0.5*(J.row(i)*x)(0,0);
            }
        }else{
            kernel.bind(v,state);
            kernel.template evaluate_local<false>();
            const auto e=kernel.template get_unrolled<0>();
            const auto d=kernel.template get_unrolled<1>();
            out=Eigen::Map<const Value>(e.values.data());
            for(Index i=0;i<F::size;++i)for(Index j=0;j<V::size;++j)J(i,j)=d(i,j);
            unpack_hessians(H,std::make_index_sequence<F::size>{});
        }
    }
};
// Separate state argument, remaining inputs are ordinary parameter variables.
template<class... P,class F,class V>
constexpr auto compile(Inputs<P...>,Outputs<F>,Differentiate<V>){
    return DifferentialKernel<F,V,P...>{};
}
}
