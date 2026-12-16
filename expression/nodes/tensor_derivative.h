#pragma once
#include "derivative.h"
#include "block.h"
#include "rotation.h"
namespace fem::expression {
namespace structured_detail {
template<class T> struct is_zero:std::false_type{};
template<class S> struct is_zero<Zero<S>>:std::true_type{};
template<class T> inline constexpr bool is_zero_v=is_zero<T>::value;
template<class A,class B> constexpr auto add(A a,B b){
    if constexpr(is_zero_v<A>&&std::same_as<typename A::shape,typename B::shape>)return b;
    else if constexpr(is_zero_v<B>&&std::same_as<typename A::shape,typename B::shape>)return a;
    else return a+b;
}
template<class A,class B> constexpr auto sub(A a,B b){
    if constexpr(is_zero_v<B>&&std::same_as<typename A::shape,typename B::shape>)return a;
    else return a-b;
}
template<class A,class B> constexpr auto mul(A a,B b){
    using R=decltype(a*b);
    if constexpr(is_zero_v<A>||is_zero_v<B>)return zero<typename R::shape>();
    else return a*b;
}
template<class A,class B> constexpr auto had(A a,B b){
    using R=decltype(hadamard(a,b));
    if constexpr(is_zero_v<A>||is_zero_v<B>)return zero<typename R::shape>();
    else return hadamard(a,b);
}
template<class A,class B> constexpr auto inner(A a,B b){
    if constexpr(is_zero_v<A>||is_zero_v<B>)return zero<Shape<>>();
    else return dot(a,b);
}
template<class S,Index K> struct Basis : Expression<Basis<S,K>,S>{
    static_assert(K<S::size);
    static constexpr auto lower(detail::Graph&){std::array<detail::Id,S::size> a{};a[K]=1;return a;}
};
// Generic fallback preserves the output tensor shape but differentiates
// the unsupported primitive in the existing scalar backend.
template<class F,class V,Index K> struct LocalDerivative : Expression<LocalDerivative<F,V,K>,typename F::shape>{
    static constexpr auto lower(detail::Graph& g){
        const auto f=detail::lower<F>(g);const auto v=detail::lower<V>(g);
        detail::DerivativeSweep sweep{g,v[K]};std::array<detail::Id,F::size> r{};
        for(Index i=0;i<F::size;++i)r[i]=sweep.diff(f[i]);return r;
    }
};
template<class F,class V,Index K> struct Rule{
    static constexpr auto apply(){return LocalDerivative<F,V,K>{};}
};
template<class F,class V,Index K> constexpr auto d(){return Rule<F,V,K>::apply();}
template<Index I,class S,class V,Index K> struct Rule<Variable<I,S>,V,K>{
    static constexpr auto apply(){if constexpr(I==V::id){static_assert(std::same_as<S,typename V::shape>);return Basis<S,K>{};}else return zero<S>();}
};
template<long N,long D,class V,Index K> struct Rule<Constant<N,D>,V,K>{static constexpr auto apply(){return zero<Shape<>>();}};
template<Index N,class V,Index K> struct Rule<Identity<N>,V,K>{static constexpr auto apply(){return zero<Shape<N,N>>();}};
template<class S,class V,Index K> struct Rule<Zero<S>,V,K>{static constexpr auto apply(){return zero<S>();}};
template<class S,Index I,class V,Index K> struct Rule<Basis<S,I>,V,K>{static constexpr auto apply(){return zero<S>();}};
template<class A,class B,class V,Index K> struct Rule<Add<A,B>,V,K>{
    static constexpr auto apply(){return add(d<A,V,K>(),d<B,V,K>());}
};
template<class A,class B,class V,Index K> struct Rule<Subtract<A,B>,V,K>{
    static constexpr auto apply(){return sub(d<A,V,K>(),d<B,V,K>());}
};
template<class A,class B,class V,Index K> struct Rule<Multiply<A,B>,V,K>{
    static constexpr auto apply(){return add(had(d<A,V,K>(),B{}),had(A{},d<B,V,K>()));}
};
template<class A,class B,class V,Index K> struct Rule<Divide<A,B>,V,K>{
    static constexpr auto apply(){return sub(had(d<A,V,K>(),B{}),had(A{},d<B,V,K>()))/hadamard(B{},B{});}
};
template<class A,class B,class V,Index K> struct Rule<MatMul<A,B>,V,K>{
    static constexpr auto apply(){return add(mul(d<A,V,K>(),B{}),mul(A{},d<B,V,K>()));}
};
template<class A,class B,class V,Index K> struct Rule<Dot<A,B>,V,K>{
    static constexpr auto apply(){return add(inner(d<A,V,K>(),B{}),inner(A{},d<B,V,K>()));}
};
template<class A,class V,Index K> struct Rule<Inverse<A>,V,K>{
    static constexpr auto apply(){return mul(mul(constant<-1>()*inverse(A{}),d<A,V,K>()),inverse(A{}));}
};
template<class A,class V,Index K> struct Rule<Transpose<A>,V,K>{
    static constexpr auto apply(){return transpose(d<A,V,K>());}
};
template<Index I,Index J,class A,class V,Index K> struct Rule<SwapAxes<I,J,A>,V,K>{
    static constexpr auto apply(){return swap_axes<I,J>(d<A,V,K>());}
};
template<class A,Index I,class V,Index K> struct Rule<Component<A,I>,V,K>{
    static constexpr auto apply(){return at<I>(d<A,V,K>());}
};
template<class A,class S,class V,Index K> struct Rule<Reshape<A,S>,V,K>{
    static constexpr auto apply(){return reshape<S>(d<A,V,K>());}
};
template<class... A,class V,Index K> struct Rule<Stack<A...>,V,K>{
    static constexpr auto apply(){return stack(d<A,V,K>()...);}
};
template<Index Axis,class A,class B,class V,Index K> struct Rule<Concat<Axis,A,B>,V,K>{
    static constexpr auto apply(){return concatenate<Axis>(d<A,V,K>(),d<B,V,K>());}
};
template<class A,class V,Index K> struct Rule<Symmetric<A>,V,K>{
    static constexpr auto apply(){return symmetric(d<A,V,K>());}
};
template<class A,class V,Index K> struct Rule<Diagonal<A>,V,K>{
    static constexpr auto apply(){return diagonal(d<A,V,K>());}
};
template<class A,class B,class V,Index K> struct Rule<Outer<A,B>,V,K>{
    static constexpr auto apply(){return add(outer(d<A,V,K>(),B{}),outer(A{},d<B,V,K>()));}
};
template<Index Start,Index Count,class A,class V,Index K> struct Rule<Slice<Start,Count,A>,V,K>{
    static constexpr auto apply(){return slice<Start,Count>(d<A,V,K>());}
};
template<class A,class B,class V,Index K> struct Rule<Cross<A,B>,V,K>{
    static constexpr auto apply(){
        constexpr auto a=d<A,V,K>();constexpr auto b=d<B,V,K>();
        if constexpr(is_zero_v<std::remove_cv_t<decltype(a)>> && is_zero_v<std::remove_cv_t<decltype(b)>>)return zero<Shape<3>>();
        else return add(cross(a,B{}),cross(A{},b));
    }
};
template<detail::Op O,class A,class V,Index K> struct Rule<RotationScalar<O,A>,V,K>{
    static constexpr auto apply(){
        using D=decltype(d<A,V,K>());
        if constexpr(is_zero_v<D>)return zero<Shape<>>();
        else{
            static_assert(O!=detail::Op::sinc2_d2&&O!=detail::Op::cosc2_d2,"rotation derivative order > 2");
            return mul(rotation_scalar_expression<static_cast<detail::Op>(static_cast<unsigned>(O)+1)>(A{}),D{});
        }
    }
};
template<class T,class A,class V,Index K> struct Rule<Rotate<T,A>,V,K>{
    static constexpr auto apply(){return d<decltype(rodrigues(T{},A{})),V,K>();}
};
// Polynomial determinant avoids introducing an inverse at singular inputs.
template<class A> constexpr auto determinant_polynomial(){
    constexpr auto a=A{};
    return at<0>(a)*(at<4>(a)*at<8>(a)-at<5>(a)*at<7>(a))
          -at<1>(a)*(at<3>(a)*at<8>(a)-at<5>(a)*at<6>(a))
          +at<2>(a)*(at<3>(a)*at<7>(a)-at<4>(a)*at<6>(a));
}
template<class A,class V,Index K> struct Rule<Determinant<A>,V,K>{
    static constexpr auto apply(){return d<decltype(determinant_polynomial<A>()),V,K>();}
};
// Each column is a shaped expression. Assembly adds the variable's axes
// at the end, not between the original tensor's axes.
template<class S,class VS,class... C> struct Columns : Expression<Columns<S,VS,C...>,append_shape_t<S,VS>>{
    static_assert(sizeof...(C)==VS::size);
    static constexpr auto lower(detail::Graph& g){
        std::array<detail::Id,S::size*VS::size> out{};Index j=0;
        auto put=[&](auto col){for(Index i=0;i<S::size;++i)out[i*VS::size+j]=col[i];++j;};
        (put(detail::lower<C>(g)),...);return out;
    }
};
template<class S,class VS,class... C,class V,Index K> struct Rule<Columns<S,VS,C...>,V,K>{
    static constexpr auto apply(){return Columns<S,VS,decltype(d<C,V,K>())...>{};}
};
template<class F,class V,Index... K> constexpr auto derivative_impl(std::index_sequence<K...>){
    return Columns<typename F::shape,typename V::shape,decltype(d<F,V,K>())...>{};
}
}
template<Expr F,Index I,class S> constexpr auto tensor_derivative(F,Variable<I,S>){
    return structured_detail::derivative_impl<F,Variable<I,S>>(std::make_index_sequence<S::size>{});
}
template<Expr F,Index I,class S> constexpr auto tensor_jacobian(F f,Variable<I,S> v){
    return reshape<Shape<F::size,S::size>>(tensor_derivative(f,v));
}
template<Expr F,Index I,class S> constexpr auto tensor_hessian(F f,Variable<I,S> v){
    static_assert(F::shape::rank==0);
    return reshape<Shape<S::size,S::size>>(tensor_derivative(tensor_derivative(f,v),v));
}
}
